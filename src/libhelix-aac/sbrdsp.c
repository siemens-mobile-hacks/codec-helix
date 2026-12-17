/* ***** BEGIN LICENSE BLOCK *****
 *
 * Portions Copyright (c) 1995-2005 RealNetworks, Inc. All Rights Reserved.
 *
 * The contents of this file, and the files included with this file,
 * are subject to the current version of the RealNetworks Public
 * Source License (the "RPSL") available at
 * http://www.helixcommunity.org/content/rpsl unless you have licensed
 * the file under the current version of the RealNetworks Community
 * Source License (the "RCSL") available at
 * http://www.helixcommunity.org/content/rcsl, in which case the RCSL
 * will apply. You may also obtain the license terms directly from
 * RealNetworks.  You may not use this file except in compliance with
 * the RPSL or, if you have a valid RCSL with RealNetworks applicable
 * to this file, the RCSL.  Please see the applicable RPSL or RCSL for
 * the rights, obligations and limitations governing use of the
 * contents of the file.
 *
 * This file is part of the Helix DNA Technology. RealNetworks is the
 * developer of the Original Code and owns the copyrights in the
 * portions it created.
 *
 * This file, and the files included with this file, is distributed
 * and made available on an 'AS IS' basis, WITHOUT WARRANTY OF ANY
 * KIND, EITHER EXPRESS OR IMPLIED, AND REALNETWORKS HEREBY DISCLAIMS
 * ALL SUCH WARRANTIES, INCLUDING WITHOUT LIMITATION, ANY WARRANTIES
 * OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE, QUIET
 * ENJOYMENT OR NON-INFRINGEMENT.
 *
 * Technology Compatibility Kit Test Suite(s) Location:
 *    http://www.helixcommunity.org/content/tck
 *
 * Contributor(s):
 *
 * ***** END LICENSE BLOCK ***** */

/**************************************************************************************
 * sbrdsp.c - low power SBR of channel pairs and the synthesis QMF of mono elements offloaded through AACDspOps
 *            (aacdsp.h)
 **************************************************************************************/

#include <string.h>
#include "sbr.h"
#include "ps.h"

#ifdef AAC_DSP_SBR
#define STAGE_SYNTHESIS		5	/* of a mono element, behind the stages of DspStepLP */

/* exponent of the synthesis input: the largest band exponent of the bands it uses */
static int DspSynthExponent(PSInfoSBR *psi)
{
	int k, ej = 0;

	for (k = 0; k < MAX(psi->dspNb0, psi->dspNb1); k++)
		ej = MAX(ej, psi->dspE[k]);
	return ej;
}

/**************************************************************************************
 * Function:    DspStepLP
 *
 * Description: takes the results of the finished job of the queued channel pair, runs the CPU part that follows
 *                (LPC coefficients, gains) and queues the next job
 *
 * Notes:       stages per channel: 1 analysis (first half), 2 analysis (second half) + pack, 3 HF patch + energies,
 *                4 gains + synthesis, then the PCM; the state of the frame (grid, envelopes, frequency tables)
 *                stays untouched until the pair is done (DrainSBRDsp before the next SBR bitstream)
 **************************************************************************************/
static void DspStepLP(AACDecInfo *aacDecInfo, PSInfoSBR *psi)
{
	const AACDspOps *ops = aacDecInfo->dspOps;
	void *context = aacDecInfo->dspContext;
	int ch = psi->dspCh, chIdx = psi->dspChBase + ch, k, j;
	SBRHeader *sbrHdr = &psi->sbrHdr[psi->dspChBase];
	SBRFreq *sbrFreq = &psi->sbrFreq[psi->dspChBase];
	SBRGrid *sbrGrid = &psi->sbrGrid[chIdx];
	SBRChan *sbrChan = &psi->sbrChan[chIdx];
	int nhb = sbrFreq->numQMFBands, nenv = sbrGrid->numEnv;
	int iStart = sbrGrid->envTimeBorder[0] + HF_ADJ, iEnd = sbrGrid->envTimeBorder[nenv] + HF_ADJ;
	short envb[MAX_NUM_ENV + 1];

	for (j = 0; j <= nenv; j++)
		envb[j] = sbrGrid->envTimeBorder[j] + HF_ADJ;

	switch (psi->dspStage) {
	case 1:
		ops->sbrAnalysis(context, chIdx, psi->dspIn[ch], psi->dspFBits, sbrFreq->kStart, 1);
		psi->dspStage = 2;
		break;
	case 2:
		ops->sbrPackResult(context, sbrFreq->kStart, psi->dspCov, psi->dspE);
		if (psi->dspUpsample) {
			psi->dspNb0 = psi->dspNb1 = 32;
			ops->sbrSynthesis(context, chIdx, 32, 0, 32, DspSynthExponent(psi));
			psi->dspStage = 4;
			break;
		}
		DspGenerateHighFreq(psi, sbrFreq, sbrChan, psi->dspCov, psi->dspPatch);
		ops->sbrPatch(context, sbrFreq->kStart, nhb, iStart, iEnd, psi->dspPatch, nenv, envb);
		psi->dspStage = 3;
		break;
	case 3:
		{
			int noise0, sin0;

			ops->sbrPatchResult(context, nhb, nenv, psi->dspEner, psi->dspE);
			DspAdjustHighFreq(psi, sbrHdr, sbrGrid, sbrFreq, sbrChan, ch, psi->dspEner, psi->dspE, psi->dspGq,
				psi->dspSines, psi->dspEo, &noise0, &sin0);
			if (sbrHdr->count > 0)
				sbrChan->reset = 0;
			ops->sbrGain(context, sbrFreq->kStart, nhb, iStart, iEnd, nenv, psi->dspGq, psi->dspSines, psi->dspEo,
				noise0, sin0);
			for (k = sbrFreq->kStart; k < sbrFreq->kStart + nhb; k++)
				psi->dspE[k] = psi->dspEo[k];
			psi->dspNb1 = sbrFreq->kStart + nhb;
			ops->sbrSynthesis(context, chIdx, psi->dspNb0, iStart, psi->dspNb1, DspSynthExponent(psi));
			psi->dspStage = 4;
		}
		break;
	case 4:
		ops->sbrPcm(context, chIdx, psi->dspOut + (psi->dspMix ? 0 : ch), psi->dspStride, psi->dspMix && ch == 1);
		if (ch == 0) {
			psi->dspCh = 1;
			psi->dspNb0 = psi->dspNb0Pair;
			ops->sbrAnalysis(context, chIdx + 1, psi->dspIn[1], psi->dspFBits, sbrFreq->kStart, 0);
			psi->dspStage = 1;
		} else {
			psi->dspStage = 0;
		}
		break;
	}
}

/**************************************************************************************
 * Function:    DspQueueSBR
 *
 * Description: queues the low power SBR of a channel pair to the offload processor; the jobs run while Helix
 *                decodes the next AAC core (PollSBRDsp between its steps), the PCM is complete after DrainSBRDsp
 *
 * Return:      0 if the offload processor does not take the pair (nothing changed), 1 if it does
 **************************************************************************************/
int DspQueueSBR(AACDecInfo *aacDecInfo, PSInfoSBR *psi, SBRFreq *sbrFreq, int chBase, int upsampleOnly, short *outptr,
	int outStride, int mixOut)
{
	int ch;

	if (aacDecInfo->rawSampleBytes != 4 || !aacDecInfo->rawSampleBuf[0] || !aacDecInfo->rawSampleBuf[1])
		return 0;
	if (!aacDecInfo->dspOps || !aacDecInfo->dspOps->sbrAnalysis)
		return 0;
	if (!aacDecInfo->dspOps->sbrAnalysis(aacDecInfo->dspContext, chBase, (int *)aacDecInfo->rawSampleBuf[0],
			aacDecInfo->rawSampleFBits, sbrFreq->kStart, 0))
		return 0;
	for (ch = 0; ch < 2; ch++)
		memcpy(psi->dspIn[ch], aacDecInfo->rawSampleBuf[ch], sizeof(psi->dspIn[ch]));
	psi->dspFBits = aacDecInfo->rawSampleFBits;
	psi->dspChBase = chBase;
	psi->dspCh = 0;
	psi->dspUpsample = upsampleOnly;
	psi->dspOut = outptr;
	psi->dspStride = outStride;
	psi->dspMix = mixOut;
	psi->dspNb0Pair = psi->dspNb0 = sbrFreq->kStartPrev + sbrFreq->numQMFBandsPrev;
	psi->dspFrame = aacDecInfo->frameCount;
	psi->dspStage = 1;
	return 1;
}

/**************************************************************************************
 * Function:    DspQueueSynthesis
 *
 * Description: queues the synthesis QMF of a mono element, with parametric stereo if ps is set; the slots go to the
 *                offload processor when it is ready for them (DspStepSynthesis)
 *
 * Notes:       copyRight: stereo output without stereo parameters, the right channel is a copy
 *              XBuf and the PS state of the frame stay untouched until the frame is done
 *
 * Return:      0 if the offload processor does not take the frame, 1 if it does
 **************************************************************************************/
int DspQueueSynthesis(AACDecInfo *aacDecInfo, PSInfoSBR *psi, SBRFreq *sbrFreq, SBRGrid *sbrGrid, int upsampleOnly,
	int ps, int copyRight, short *outptr, int outStride)
{
	int border = upsampleOnly ? 0 : sbrGrid->envTimeBorder[0];
	int nb0 = sbrFreq->kStartPrev + sbrFreq->numQMFBandsPrev;
	int nb1 = upsampleOnly ? 32 : sbrFreq->kStart + sbrFreq->numQMFBands;
	unsigned int peak = 0;

	if (!aacDecInfo->dspOps || !aacDecInfo->dspOps->qmfStart)
		return 0;
#ifdef AAC_ENABLE_PS
	if (ps)
		peak = FindPSPeak((const PSInfoPS *)aacDecInfo->psInfoPS, psi->XBuf, border > 0 ? MAX(nb0, nb1) : nb1);
#endif
	if (!aacDecInfo->dspOps->qmfStart(aacDecInfo->dspContext, ps ? 2 : 1, peak))
		return 0;
	psi->dspSlot = 0;
	psi->dspBorder = border;
	psi->dspNb0 = nb0;
	psi->dspNb1 = nb1;
	psi->dspPS = ps;
	psi->dspCopyRight = copyRight;
	psi->dspOut = outptr;
	psi->dspStride = outStride;
	psi->dspFrame = aacDecInfo->frameCount;
	psi->dspStage = STAGE_SYNTHESIS;
	PollSBRDsp(aacDecInfo);
	return 1;
}

/* hands over the next time slot of the queued mono element, or ends the frame after the last one */
static void DspStepSynthesis(AACDecInfo *aacDecInfo, PSInfoSBR *psi)
{
	const AACDspOps *ops = aacDecInfo->dspOps;
	int l = psi->dspSlot++;
	AACDspSlot slot = { 0 };
#ifdef AAC_ENABLE_PS
	PSInfoPS *ps = (PSInfoPS *)aacDecInfo->psInfoPS;
	int hybrid[10][2], gain[PS_PAR_BANDS];
#endif

	if (l == 32) {
		ops->qmfFinish(aacDecInfo->dspContext);
#ifdef AAC_ENABLE_PS
		if (psi->dspPS)
			ApplyPSEnd(ps);
#endif
		for (l = 0; l < 64 * 32 && psi->dspCopyRight; l++)
			psi->dspOut[2*l + 1] = psi->dspOut[2*l];
		psi->dspStage = 0;
		return;
	}

	slot.bands = psi->XBuf[l + HF_ADJ][0];
	slot.nBands = l < psi->dspBorder ? psi->dspNb0 : psi->dspNb1;
#ifdef AAC_ENABLE_PS
	if (psi->dspPS) {
		AnalyzePSSlot(ps, psi->XBuf, l, hybrid, gain);
		slot.hybrid = (const int (*)[2])hybrid;
		slot.mixLeft = ps->h02;
		slot.mixRight = ps->h13;
		slot.gain = gain;
	}
#endif
	ops->qmfSynthesis(aacDecInfo->dspContext, &slot, psi->dspOut + 64 * psi->dspStride * l, psi->dspStride);
}

void ResetDspDelay(AACDecInfo *aacDecInfo, int ch)
{
	if (aacDecInfo->dspOps && aacDecInfo->dspOps->qmfStart)
		aacDecInfo->dspOps->qmfReset(aacDecInfo->dspContext, ch);
}

static void DspStep(AACDecInfo *aacDecInfo, PSInfoSBR *psi)
{
	if (psi->dspStage == STAGE_SYNTHESIS)
		DspStepSynthesis(aacDecInfo, psi);
	else
		DspStepLP(aacDecInfo, psi);
}

void PollSBRDsp(AACDecInfo *aacDecInfo)
{
	PSInfoSBR *psi = (PSInfoSBR *)aacDecInfo->psInfoSBR;

	while (psi && psi->dspStage && aacDecInfo->dspOps->sbrIdle(aacDecInfo->dspContext))
		DspStep(aacDecInfo, psi);
}

void DrainSBRDsp(AACDecInfo *aacDecInfo)
{
	PSInfoSBR *psi = (PSInfoSBR *)aacDecInfo->psInfoSBR;

	while (psi && psi->dspStage) {
		aacDecInfo->dspOps->sbrWait(aacDecInfo->dspContext);
		DspStep(aacDecInfo, psi);
	}
}

/* a frame that queued no SBR finishes the pair queued by an earlier frame, so that its PCM is complete */
void SettleSBRDsp(AACDecInfo *aacDecInfo)
{
	PSInfoSBR *psi = (PSInfoSBR *)aacDecInfo->psInfoSBR;

	if (psi && psi->dspStage && psi->dspFrame != aacDecInfo->frameCount)
		DrainSBRDsp(aacDecInfo);
}
#endif
