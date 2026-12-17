/* ***** BEGIN LICENSE BLOCK *****  
 * Source last modified: $Id: imdct.c,v 1.1 2005/02/26 01:47:35 jrecker Exp $ 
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
 * Fixed-point HE-AAC decoder
 * Jon Recker (jrecker@real.com)
 * February 2005
 *
 * imdct.c - inverse MDCT
 **************************************************************************************/

#include "coder.h"
#include "assembly.h"

#define RND_VAL		(1 << (FBITS_OUT_IMDCT-1))

/**************************************************************************************
 * Function:    DecWindowOverlap
 *
 * Description: apply synthesis window, do overlap-add, clip to 16-bit PCM,
 *                for winSequence LONG-LONG
 *
 * Inputs:      input buffer (output of type-IV DCT)
 *              overlap buffer (saved from last time)
 *              number of channels
 *              window type (sin or KBD) for input buffer
 *              window type (sin or KBD) for overlap buffer
 *
 * Outputs:     one channel, one frame of 16-bit PCM, interleaved by nChans
 *
 * Return:      none
 *
 * Notes:       this processes one channel at a time, but skips every other sample in
 *                the output buffer (pcm) for stereo interleaving
 *              this should fit in registers on ARM
 *
 * TODO:        ARM5E version with saturating overlap/add (QADD)
 *              asm code with free pointer updates, better load scheduling
 **************************************************************************************/
/*__attribute__ ((section (".data")))*/ static void DecWindowOverlap(int *buf0, int *over0, short *pcm0, int nChans, int winTypeCurr, int winTypePrev)
{
	int in, w0, w1, f0, f1;
	int *buf1, *over1;
	short *pcm1;
	const Window *wndPrev, *wndCurr;

	buf0 += (1024 >> 1);
	buf1  = buf0  - 1;
	pcm1  = pcm0 + (1024 - 1) * nChans;
	over1 = over0 + 1024 - 1;

	wndPrev = (winTypePrev == 1 ? KBD_WINDOW(1) : SIN_WINDOW(1));
	if (winTypeCurr == winTypePrev) {
		/* cut window loads in half since current and overlap sections use same symmetric window */
		do {
			WINDOW_LOAD(w0, w1, wndPrev);
			in = *buf0++;

			f0 = WINDOW_MUL0(w0, in);
			f1 = WINDOW_MUL1(w1, in);

			in = *over0;	
			*pcm0 = CLIPTOSHORT( (in - f0 + RND_VAL) >> FBITS_OUT_IMDCT );
			pcm0 += nChans;

			in = *over1;	
			*pcm1 = CLIPTOSHORT( (in + f1 + RND_VAL) >> FBITS_OUT_IMDCT );
			pcm1 -= nChans;

			in = *buf1--;
			*over1-- = WINDOW_MUL0(w0, in);
			*over0++ = WINDOW_MUL1(w1, in);
		} while (over0 < over1);
	} else {
		/* different windows for current and overlap parts - should still fit in registers on ARM w/o stack spill */
		wndCurr = (winTypeCurr == 1 ? KBD_WINDOW(1) : SIN_WINDOW(1));
		do {
			WINDOW_LOAD(w0, w1, wndPrev);
			in = *buf0++;

			f0 = WINDOW_MUL0(w0, in);
			f1 = WINDOW_MUL1(w1, in);

			in = *over0;	
			*pcm0 = CLIPTOSHORT( (in - f0 + RND_VAL) >> FBITS_OUT_IMDCT );
			pcm0 += nChans;

			in = *over1;	
			*pcm1 = CLIPTOSHORT( (in + f1 + RND_VAL) >> FBITS_OUT_IMDCT );
			pcm1 -= nChans;

			WINDOW_LOAD(w0, w1, wndCurr);
			in = *buf1--;

			*over1-- = WINDOW_MUL0(w0, in);
			*over0++ = WINDOW_MUL1(w1, in);
		} while (over0 < over1);
	}
}

/**************************************************************************************
 * Function:    DecWindowOverlapLongStart
 *
 * Description: apply synthesis window, do overlap-add, clip to 16-bit PCM,
 *                for winSequence LONG-START
 *
 * Inputs:      input buffer (output of type-IV DCT)
 *              overlap buffer (saved from last time)
 *              number of channels
 *              window type (sin or KBD) for input buffer
 *              window type (sin or KBD) for overlap buffer
 *
 * Outputs:     one channel, one frame of 16-bit PCM, interleaved by nChans
 *
 * Return:      none
 *
 * Notes:       this processes one channel at a time, but skips every other sample in
 *                the output buffer (pcm) for stereo interleaving
 *              this should fit in registers on ARM
 *
 * TODO:        ARM5E version with saturating overlap/add (QADD)
 *              asm code with free pointer updates, better load scheduling
 **************************************************************************************/
 /*__attribute__ ((section (".data")))*/ static void DecWindowOverlapLongStart(int *buf0, int *over0, short *pcm0, int nChans, int winTypeCurr, int winTypePrev)
{
	int i,  in, w0, w1, f0, f1;
	int *buf1, *over1;
	short *pcm1;
	const Window *wndPrev, *wndCurr;

	buf0 += (1024 >> 1);
	buf1  = buf0  - 1;
	pcm1  = pcm0 + (1024 - 1) * nChans;
	over1 = over0 + 1024 - 1;

	wndPrev = (winTypePrev == 1 ? KBD_WINDOW(1) : SIN_WINDOW(1));
	i = 448;	/* 2 outputs, 2 overlaps per loop */
	do {
		WINDOW_LOAD(w0, w1, wndPrev);
		in = *buf0++;

		f0 = WINDOW_MUL0(w0, in);
		f1 = WINDOW_MUL1(w1, in);

		in = *over0;	
		*pcm0 = CLIPTOSHORT( (in - f0 + RND_VAL) >> FBITS_OUT_IMDCT );
		pcm0 += nChans;

		in = *over1;	
		*pcm1 = CLIPTOSHORT( (in + f1 + RND_VAL) >> FBITS_OUT_IMDCT );
		pcm1 -= nChans;

		in = *buf1--;

		*over1-- = 0;		/* Wn = 0 for n = (2047, 2046, ... 1600) */
		*over0++ = in >> 1;	/* Wn = 1 for n = (1024, 1025, ... 1471) */
	} while (--i);

	wndCurr = (winTypeCurr == 1 ? KBD_WINDOW(0) : SIN_WINDOW(0));

	/* do 64 more loops - 2 outputs, 2 overlaps per loop */
	do {
		WINDOW_LOAD(w0, w1, wndPrev);
		in = *buf0++;

		f0 = WINDOW_MUL0(w0, in);
		f1 = WINDOW_MUL1(w1, in);

		in = *over0;	
		*pcm0 = CLIPTOSHORT( (in - f0 + RND_VAL) >> FBITS_OUT_IMDCT );
		pcm0 += nChans;

		in = *over1;	
		*pcm1 = CLIPTOSHORT( (in + f1 + RND_VAL) >> FBITS_OUT_IMDCT );
		pcm1 -= nChans;

		/* w0: W[0], W[1], ... --> W[255], W[254], ...; w1: W[127], W[126], ... --> W[128], W[129], ... */
		WINDOW_LOAD(w0, w1, wndCurr);
		in = *buf1--;

		*over1-- = WINDOW_MUL0(w0, in);	/* Wn = short window for n = (1599, 1598, ... , 1536) */
		*over0++ = WINDOW_MUL1(w1, in);	/* Wn = short window for n = (1472, 1473, ... , 1535) */
	} while (over0 < over1);
}

/**************************************************************************************
 * Function:    DecWindowOverlapLongStop
 *
 * Description: apply synthesis window, do overlap-add, clip to 16-bit PCM,
 *                for winSequence LONG-STOP
 *
 * Inputs:      input buffer (output of type-IV DCT)
 *              overlap buffer (saved from last time)
 *              number of channels
 *              window type (sin or KBD) for input buffer
 *              window type (sin or KBD) for overlap buffer
 *
 * Outputs:     one channel, one frame of 16-bit PCM, interleaved by nChans
 *
 * Return:      none
 *
 * Notes:       this processes one channel at a time, but skips every other sample in
 *                the output buffer (pcm) for stereo interleaving
 *              this should fit in registers on ARM
 *
 * TODO:        ARM5E version with saturating overlap/add (QADD)
 *              asm code with free pointer updates, better load scheduling
 **************************************************************************************/
 /*__attribute__ ((section (".data")))*/ static void DecWindowOverlapLongStop(int *buf0, int *over0, short *pcm0, int nChans, int winTypeCurr, int winTypePrev)
{
	int i, in, w0, w1, f0, f1;
	int *buf1, *over1;
	short *pcm1;
	const Window *wndPrev, *wndCurr;

	buf0 += (1024 >> 1);
	buf1  = buf0  - 1;
	pcm1  = pcm0 + (1024 - 1) * nChans;
	over1 = over0 + 1024 - 1;

	wndPrev = (winTypePrev == 1 ? KBD_WINDOW(0) : SIN_WINDOW(0));
	wndCurr = (winTypeCurr == 1 ? KBD_WINDOW(1) : SIN_WINDOW(1));

	i = 448;	/* 2 outputs, 2 overlaps per loop */
	do {
		/* Wn = 0 for n = (0, 1, ... 447) */
		/* Wn = 1 for n = (576, 577, ... 1023) */
		in = *buf0++;
		f1 = in >> 1;	/* scale since skipping multiply by Q31 */

		in = *over0;	
		*pcm0 = CLIPTOSHORT( (in + RND_VAL) >> FBITS_OUT_IMDCT );
		pcm0 += nChans;

		in = *over1;	
		*pcm1 = CLIPTOSHORT( (in + f1 + RND_VAL) >> FBITS_OUT_IMDCT );
		pcm1 -= nChans;

		WINDOW_LOAD(w0, w1, wndCurr);
		in = *buf1--;

		*over1-- = WINDOW_MUL0(w0, in);
		*over0++ = WINDOW_MUL1(w1, in);
	} while (--i);

	/* do 64 more loops - 2 outputs, 2 overlaps per loop */
	do {
		WINDOW_LOAD(w0, w1, wndPrev);	/* w0: W[0], W[1], ...W[63]; w1: W[127], W[126], ... W[64] */
		in = *buf0++;

		f0 = WINDOW_MUL0(w0, in);
		f1 = WINDOW_MUL1(w1, in);

		in = *over0;	
		*pcm0 = CLIPTOSHORT( (in - f0 + RND_VAL) >> FBITS_OUT_IMDCT );
		pcm0 += nChans;

		in = *over1;	
		*pcm1 = CLIPTOSHORT( (in + f1 + RND_VAL) >> FBITS_OUT_IMDCT );
		pcm1 -= nChans;

		WINDOW_LOAD(w0, w1, wndCurr);
		in = *buf1--;

		*over1-- = WINDOW_MUL0(w0, in);
		*over0++ = WINDOW_MUL1(w1, in);
	} while (over0 < over1);
}

/**************************************************************************************
 * Function:    DecWindowOverlapShort
 *
 * Description: apply synthesis window, do overlap-add, clip to 16-bit PCM,
 *                for winSequence EIGHT-SHORT (does all 8 short blocks)
 *
 * Inputs:      input buffer (output of type-IV DCT)
 *              overlap buffer (saved from last time)
 *              number of channels
 *              window type (sin or KBD) for input buffer
 *              window type (sin or KBD) for overlap buffer
 *
 * Outputs:     one channel, one frame of 16-bit PCM, interleaved by nChans
 *
 * Return:      none
 *
 * Notes:       this processes one channel at a time, but skips every other sample in
 *                the output buffer (pcm) for stereo interleaving
 *              this should fit in registers on ARM
 *
 * TODO:        ARM5E version with saturating overlap/add (QADD)
 *              asm code with free pointer updates, better load scheduling
 **************************************************************************************/
 /*__attribute__ ((section (".data"))) */ static void DecWindowOverlapShort(int *buf0, int *over0, short *pcm0, int nChans, int winTypeCurr, int winTypePrev)
{
	int i, in, w0, w1, f0, f1;
	int *buf1, *over1;
	short *pcm1;
	const Window *wndPrev, *wndCurr;

	wndPrev = (winTypePrev == 1 ? KBD_WINDOW(0) : SIN_WINDOW(0));
	wndCurr = (winTypeCurr == 1 ? KBD_WINDOW(0) : SIN_WINDOW(0));

	/* pcm[0-447] = 0 + overlap[0-447] */
	i = 448;
	do {
		f0 = *over0++;
		f1 = *over0++;
		*pcm0 = CLIPTOSHORT( (f0 + RND_VAL) >> FBITS_OUT_IMDCT );	pcm0 += nChans;
		*pcm0 = CLIPTOSHORT( (f1 + RND_VAL) >> FBITS_OUT_IMDCT );	pcm0 += nChans;
		i -= 2;
	} while (i);

	/* pcm[448-575] = Wp[0-127] * block0[0-127] + overlap[448-575] */
	pcm1  = pcm0 + (128 - 1) * nChans;
	over1 = over0 + 128 - 1;
	buf0 += 64;
	buf1  = buf0  - 1;
	do {
		WINDOW_LOAD(w0, w1, wndPrev);	/* w0: W[0], W[1], ...W[63]; w1: W[127], W[126], ... W[64] */
		in = *buf0++;

		f0 = WINDOW_MUL0(w0, in);
		f1 = WINDOW_MUL1(w1, in);

		in = *over0;	
		*pcm0 = CLIPTOSHORT( (in - f0 + RND_VAL) >> FBITS_OUT_IMDCT );
		pcm0 += nChans;

		in = *over1;	
		*pcm1 = CLIPTOSHORT( (in + f1 + RND_VAL) >> FBITS_OUT_IMDCT );
		pcm1 -= nChans;

		WINDOW_LOAD(w0, w1, wndCurr);
		in = *buf1--;

		/* save over0/over1 for next short block, in the slots just vacated */
		*over1-- = WINDOW_MUL0(w0, in);
		*over0++ = WINDOW_MUL1(w1, in);
	} while (over0 < over1);

	/* pcm[576-703] = Wc[128-255] * block0[128-255] + Wc[0-127] * block1[0-127] + overlap[576-703] 
	 * pcm[704-831] = Wc[128-255] * block1[128-255] + Wc[0-127] * block2[0-127] + overlap[704-831] 
	 * pcm[832-959] = Wc[128-255] * block2[128-255] + Wc[0-127] * block3[0-127] + overlap[832-959] 
	 */
	for (i = 0; i < 3; i++) {
		pcm0 += 64 * nChans;
		pcm1 = pcm0 + (128 - 1) * nChans;
		over0 += 64;
		over1 = over0 + 128 - 1;
		buf0 += 64;
		buf1 = buf0 - 1;
		wndCurr -= WINDOW_WORDS(128);

		do {
			WINDOW_LOAD(w0, w1, wndCurr);	/* w0: W[0], W[1], ...W[63]; w1: W[127], W[126], ... W[64] */
			in = *buf0++;

			f0 = WINDOW_MUL0(w0, in);
			f1 = WINDOW_MUL1(w1, in);

			in  = *(over0 - 128);	/* from last short block */
			in += *(over0 + 0);		/* from last full frame */
			*pcm0 = CLIPTOSHORT( (in - f0 + RND_VAL) >> FBITS_OUT_IMDCT );
			pcm0 += nChans;

			in  = *(over1 - 128);	/* from last short block */
			in += *(over1 + 0);		/* from last full frame */
			*pcm1 = CLIPTOSHORT( (in + f1 + RND_VAL) >> FBITS_OUT_IMDCT );
			pcm1 -= nChans;

			/* save over0/over1 for next short block, in the slots just vacated */
			in = *buf1--;
			*over1-- = WINDOW_MUL0(w0, in);
			*over0++ = WINDOW_MUL1(w1, in);
		} while (over0 < over1);
	}

	/* pcm[960-1023] = Wc[128-191] * block3[128-191] + Wc[0-63]   * block4[0-63] + overlap[960-1023]  
	 * over[0-63]    = Wc[192-255] * block3[192-255] + Wc[64-127] * block4[64-127]
	 */
	pcm0 += 64 * nChans;
	over0 -= 832;				/* points at overlap[64] */
	over1 = over0 + 128 - 1;	/* points at overlap[191] */
	buf0 += 64;
	buf1 = buf0 - 1;
	wndCurr -= WINDOW_WORDS(128);
	do {
		WINDOW_LOAD(w0, w1, wndCurr);	/* w0: W[0], W[1], ...W[63]; w1: W[127], W[126], ... W[64] */
		in = *buf0++;

		f0 = WINDOW_MUL0(w0, in);
		f1 = WINDOW_MUL1(w1, in);

		in  = *(over0 + 768);	/* from last short block */
		in += *(over0 + 896);	/* from last full frame */
		*pcm0 = CLIPTOSHORT( (in - f0 + RND_VAL) >> FBITS_OUT_IMDCT );
		pcm0 += nChans;

		in  = *(over1 + 768);	/* from last short block */
		*(over1 - 128) = in + f1;

		in = *buf1--;
		*over1-- = WINDOW_MUL0(w0, in);	/* save in overlap[128-191] */
		*over0++ = WINDOW_MUL1(w1, in);	/* save in overlap[64-127] */
	} while (over0 < over1);
	
	/* over0 now points at overlap[128] */
	
	/* over[64-191]   = Wc[128-255] * block4[128-255] + Wc[0-127] * block5[0-127] 
	 * over[192-319]  = Wc[128-255] * block5[128-255] + Wc[0-127] * block6[0-127]
	 * over[320-447]  = Wc[128-255] * block6[128-255] + Wc[0-127] * block7[0-127]  
	 * over[448-576]  = Wc[128-255] * block7[128-255]
	 */
	for (i = 0; i < 3; i++) {
		over0 += 64;
		over1 = over0 + 128 - 1;
		buf0 += 64;
		buf1 = buf0 - 1;
		wndCurr -= WINDOW_WORDS(128);
		do {
			WINDOW_LOAD(w0, w1, wndCurr);	/* w0: W[0], W[1], ...W[63]; w1: W[127], W[126], ... W[64] */
			in = *buf0++;

			f0 = WINDOW_MUL0(w0, in);
			f1 = WINDOW_MUL1(w1, in);

			/* from last short block */
			*(over0 - 128) -= f0;
			*(over1 - 128)+= f1;

			in = *buf1--;
			*over1-- = WINDOW_MUL0(w0, in);
			*over0++ = WINDOW_MUL1(w1, in);
		} while (over0 < over1);
	}

	/* over[576-1024] = 0 */ 
	i = 448;
	over0 += 64;
	do {
		*over0++ = 0;
		*over0++ = 0;
		*over0++ = 0;
		*over0++ = 0;
		i -= 4;
	} while (i);
}

/* AACSetDownmix for a stereo element, after TNS and before IMDCT: with a common window (both channels use the same
 * window sequence and shape) and no SBR in the stream (sbrEnabled is only known after the element, sbrPresent from
 * the frames before), channel 0 gets the spectrum (L + R) / 2 and returns 1, IMDCT then runs for
 * channel 0 only, its overlap holding the mix of both. Otherwise returns 0 and both channels go through IMDCT, the
 * mixed overlap copied to channel 1 first. The transform is linear, so the mono output equals the mean of the stereo
 * output, also across the switches. */
int DownmixSpectra(AACDecInfo *aacDecInfo)
{
	PSInfoBase *psi = (PSInfoBase *)aacDecInfo->psInfoBase;
	int i;

	if (aacDecInfo->downmix && psi->commonWin && !aacDecInfo->sbrPresent) {
		for (i = 0; i < AAC_MAX_NSAMPS; i++)
			psi->coef[0][i] = (psi->coef[0][i] >> 1) + (psi->coef[1][i] >> 1);
		psi->gbCurrent[0] = MIN(psi->gbCurrent[0], psi->gbCurrent[1]);
		if (!psi->overlapMixed) {
			for (i = 0; i < AAC_MAX_NSAMPS; i++)
				psi->overlap[0][i] = (psi->overlap[0][i] >> 1) + (psi->overlap[1][i] >> 1);
			psi->overlapMixed = 1;
		}
		return 1;
	}

	if (psi->overlapMixed) {
		for (i = 0; i < AAC_MAX_NSAMPS; i++)
			psi->overlap[1][i] = psi->overlap[0][i];
		psi->prevWinShape[1] = psi->prevWinShape[0];
		psi->overlapMixed = 0;
	}
	return 0;
}

#ifdef AAC_ENABLE_SBR
#ifdef HELIX_AAC_ARM_ASM
/* imdct_arm.S */
_Static_assert(FBITS_OUT_IMDCT == 3 && AAC_MAX_NSAMPS == 1024, "imdct_arm.S assumes these values");
void WriteCorePCM16(const int *in, short *outbuf, int nChans);
#endif

/* 16-bit output of channel ch (output channel chOut) of the element from its 32-bit samples in sbrWorkBuf; with
 * AACSetDownmix a channel pair comes out mono: a mixed frame has channel 0 only, otherwise channel 1 writes the mean
 * of both */
static void WriteCorePCM(AACDecInfo *aacDecInfo, PSInfoBase *psi, int ch, int chOut, int pair, short *outbuf)
{
	int i;

	if (aacDecInfo->downmix && pair) {
		if (psi->overlapMixed) {
			for (i = 0; i < AAC_MAX_NSAMPS; i++)
				outbuf[i] = CLIPTOSHORT((psi->sbrWorkBuf[0][i] + RND_VAL) >> FBITS_OUT_IMDCT);
		} else if (ch == 1) {
			for (i = 0; i < AAC_MAX_NSAMPS; i++)
				outbuf[i] = CLIPTOSHORT(((psi->sbrWorkBuf[0][i] >> 1) + (psi->sbrWorkBuf[1][i] >> 1) + RND_VAL) >> FBITS_OUT_IMDCT);
		}
		return;
	}
#ifdef HELIX_AAC_ARM_ASM
	WriteCorePCM16(psi->sbrWorkBuf[ch], outbuf + chOut, aacDecInfo->nChans);
#else
	outbuf += chOut;
	for (i = 0; i < AAC_MAX_NSAMPS; i++) {
		*outbuf = CLIPTOSHORT((psi->sbrWorkBuf[ch][i] + RND_VAL) >> FBITS_OUT_IMDCT);
		outbuf += aacDecInfo->nChans;
	}
#endif
}

/* end of a frame: the 16-bit output IMDCT left to SBR, if no SBR came in the frame after all */
void WriteDeferredPCM(AACDecInfo *aacDecInfo, short *outbuf)
{
	int pair = aacDecInfo->pcmDeferred == 2;
	int ch;

	if (!aacDecInfo->sbrEnabled) {
		for (ch = 0; ch < aacDecInfo->pcmDeferred; ch++)
			WriteCorePCM(aacDecInfo, (PSInfoBase *)aacDecInfo->psInfoBase, ch, ch, pair, outbuf);
	}
	aacDecInfo->pcmDeferred = 0;
}
#endif

/* window, overlap-add, round to PCM - optimized for each window sequence */
static void WindowOverlapPCM(PSInfoBase *psi, ICSInfo *icsInfo, int ch, int chOut, short *outbuf, int nChans)
{
	if (icsInfo->winSequence == 0)
		DecWindowOverlap(psi->coef[ch], psi->overlap[chOut], outbuf, nChans, icsInfo->winShape, psi->prevWinShape[chOut]);
	else if (icsInfo->winSequence == 1)
		DecWindowOverlapLongStart(psi->coef[ch], psi->overlap[chOut], outbuf, nChans, icsInfo->winShape, psi->prevWinShape[chOut]);
	else if (icsInfo->winSequence == 2)
		DecWindowOverlapShort(psi->coef[ch], psi->overlap[chOut], outbuf, nChans, icsInfo->winShape, psi->prevWinShape[chOut]);
	else if (icsInfo->winSequence == 3)
		DecWindowOverlapLongStop(psi->coef[ch], psi->overlap[chOut], outbuf, nChans, icsInfo->winShape, psi->prevWinShape[chOut]);
}

/**************************************************************************************
 * Function:    IMDCT
 *
 * Description: inverse transform and convert to 16-bit PCM
 *
 * Inputs:      valid AACDecInfo struct
 *              index of current channel (0 for SCE/LFE, 0 or 1 for CPE)
 *              output channel (range = [0, nChans-1])
 *
 * Outputs:     complete frame of decoded PCM, after inverse transform
 *
 * Return:      0 if successful, -1 if error
 *
 * Notes:       If AAC_ENABLE_SBR is defined at compile time then window + overlap 
 *                does NOT clip to 16-bit PCM and does NOT interleave channels
 *              If AAC_ENABLE_SBR is NOT defined at compile time, then window + overlap 
 *                does clip to 16-bit PCM and interleaves channels
 *              If SBR is enabled at compile time, but we don't know whether it is
 *                actually used for this frame (e.g. the first frame of a stream),
 *                we need to produce both clipped 16-bit PCM in outbuf AND
 *                unclipped 32-bit PCM in the SBR input buffer. In this case we make
 *                a separate pass over the 32-bit PCM to produce 16-bit PCM output.
 *              A stream without SBR so far skips that pass after its first frame: window + overlap clip to
 *                16-bit PCM directly (AACDecode leaves SBR first found in such a frame to the next frame)
 **************************************************************************************/
int IMDCT(AACDecInfo *aacDecInfo, int ch, int chOut, short *outbuf)
{
	int i;
	PSInfoBase *psi;
	ICSInfo *icsInfo;

	/* validate pointers */
	if (!aacDecInfo || !aacDecInfo->psInfoBase)
		return -1;
	psi = (PSInfoBase *)(aacDecInfo->psInfoBase);
	icsInfo = (ch == 1 && psi->commonWin == 1) ? &(psi->icsInfo[0]) : &(psi->icsInfo[ch]);
	outbuf += chOut;

#ifdef HELIX_AAC_DSP
	if (!aacDecInfo->sbrPresent && aacDecInfo->dspOps && aacDecInfo->dspOps->transform(aacDecInfo->dspContext, chOut,
			aacDecInfo->downmixFrame ? 1 : aacDecInfo->nChans, psi->coef[ch], icsInfo->winSequence, icsInfo->winShape,
			psi->prevWinShape[chOut], outbuf)) {
		aacDecInfo->rawSampleBuf[ch] = 0;
		aacDecInfo->rawSampleBytes = 0;
		aacDecInfo->rawSampleFBits = 0;
		psi->prevWinShape[chOut] = icsInfo->winShape;
		return 0;
	}
#endif

	/* optimized type-IV DCT (operates inplace) */
	if (icsInfo->winSequence == 2) {
		/* 8 short blocks */
		for (i = 0; i < 8; i++)
			DCT4(0, psi->coef[ch] + i*128, psi->gbCurrent[ch]);
	} else {
		/* 1 long block */
		DCT4(1, psi->coef[ch], psi->gbCurrent[ch]);
	}
#ifdef AAC_DSP_SBR
	PollSBRDsp(aacDecInfo);
#endif

#ifdef AAC_ENABLE_SBR
	if (!aacDecInfo->sbrPresent && !aacDecInfo->downmix && aacDecInfo->frameCount > 0) {
		WindowOverlapPCM(psi, icsInfo, ch, chOut, outbuf, aacDecInfo->nChans);
		aacDecInfo->rawSampleBuf[ch] = 0;
		aacDecInfo->rawSampleBytes = 0;
		aacDecInfo->rawSampleFBits = 0;
		psi->prevWinShape[chOut] = icsInfo->winShape;
		return 0;
	}

	/* window, overlap-add, don't clip to short (send to SBR decoder) 
	 * store the decoded 32-bit samples in top half (second AAC_MAX_NSAMPS samples) of coef buffer
	 */
	if (icsInfo->winSequence == 0)
		DecWindowOverlapNoClip(psi->coef[ch], psi->overlap[chOut], psi->sbrWorkBuf[ch], icsInfo->winShape, psi->prevWinShape[chOut]);
	else if (icsInfo->winSequence == 1)
		DecWindowOverlapLongStartNoClip(psi->coef[ch], psi->overlap[chOut], psi->sbrWorkBuf[ch], icsInfo->winShape, psi->prevWinShape[chOut]);
	else if (icsInfo->winSequence == 2)
		DecWindowOverlapShortNoClip(psi->coef[ch], psi->overlap[chOut], psi->sbrWorkBuf[ch], icsInfo->winShape, psi->prevWinShape[chOut]);
	else if (icsInfo->winSequence == 3)
		DecWindowOverlapLongStopNoClip(psi->coef[ch], psi->overlap[chOut], psi->sbrWorkBuf[ch], icsInfo->winShape, psi->prevWinShape[chOut]);

	if (!aacDecInfo->sbrEnabled) {
		int pair = aacDecInfo->currBlockID == AAC_ID_CPE;
		/* sbrEnabled is only known after the element: in a stream with SBR the output of SBR replaces this, so an
		 * element covering all channels leaves it to the end of the frame (WriteDeferredPCM) */
		if (aacDecInfo->sbrPresent && (pair ? 2 : 1) == aacDecInfo->nChans)
			aacDecInfo->pcmDeferred = pair ? 2 : 1;
		else
			WriteCorePCM(aacDecInfo, psi, ch, chOut, pair, outbuf - chOut);
	}

	aacDecInfo->rawSampleBuf[ch] = psi->sbrWorkBuf[ch];
	aacDecInfo->rawSampleBytes = sizeof(int);
	aacDecInfo->rawSampleFBits = FBITS_OUT_IMDCT;
#else
	WindowOverlapPCM(psi, icsInfo, ch, chOut, outbuf, aacDecInfo->nChans);

	aacDecInfo->rawSampleBuf[ch] = 0;
	aacDecInfo->rawSampleBytes = 0;
	aacDecInfo->rawSampleFBits = 0;
#endif

	psi->prevWinShape[chOut] = icsInfo->winShape;

	return 0;
}
