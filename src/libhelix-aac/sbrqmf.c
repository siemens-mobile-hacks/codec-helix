/* ***** BEGIN LICENSE BLOCK *****  
 * Source last modified: $Id: sbrqmf.c,v 1.2 2005/05/19 20:45:20 jrecker Exp $ 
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
 * sbrqmf.c - analysis and synthesis QMF filters for SBR
 **************************************************************************************/

#include "sbr.h"
#include "assembly.h"

#ifdef HELIX_AAC_ARM_ASM
void QMFAnalysisConvReorder(const unsigned int *cTab16, const int *newest, int *tBuf);
#endif

/* PreMultiply64() table
 * format = Q30
 * reordered for sequential access
 *
 * for (i = 0; i < 64/4; i++) {
 *   angle = (i + 0.25) * M_PI / nmdct;
 *   x = (cos(angle) + sin(angle));
 *   x =  sin(angle);
 * 
 *   angle = (nmdct/2 - 1 - i + 0.25) * M_PI / nmdct;
 *   x = (cos(angle) + sin(angle));
 *   x =  sin(angle);
 * }
 */
#ifndef HELIX_AAC_ARMV5E
static const int cos4sin4tab64[64] PROGMEM = {
	0x40c7d2bd, 0x00c90e90, 0x424ff28f, 0x3ff4e5e0, 0x43cdd89a, 0x03ecadcf, 0x454149fc, 0x3fc395f9,
	0x46aa0d6d, 0x070de172, 0x4807eb4b, 0x3f6af2e3, 0x495aada2, 0x0a2abb59, 0x4aa22036, 0x3eeb3347,
	0x4bde1089, 0x0d415013, 0x4d0e4de2, 0x3e44a5ef, 0x4e32a956, 0x104fb80e, 0x4f4af5d1, 0x3d77b192,
	0x50570819, 0x135410c3, 0x5156b6d9, 0x3c84d496, 0x5249daa2, 0x164c7ddd, 0x53304df6, 0x3b6ca4c4,
	0x5409ed4b, 0x19372a64, 0x54d69714, 0x3a2fcee8, 0x55962bc0, 0x1c1249d8, 0x56488dc5, 0x38cf1669,
	0x56eda1a0, 0x1edc1953, 0x57854ddd, 0x374b54ce, 0x580f7b19, 0x2192e09b, 0x588c1404, 0x35a5793c,
	0x58fb0568, 0x2434f332, 0x595c3e2a, 0x33de87de, 0x59afaf4c, 0x26c0b162, 0x59f54bee, 0x31f79948,
	0x5a2d0957, 0x29348937, 0x5a56deec, 0x2ff1d9c7, 0x5a72c63b, 0x2b8ef77d, 0x5a80baf6, 0x2dce88aa,
};
#endif

/* PostMultiply64() table
 * format = Q30
 * reordered for sequential access
 *
 * for (i = 0; i <= (32/2); i++) {
 *   angle = i * M_PI / 64;
 *   x = (cos(angle) + sin(angle));
 *   x = sin(angle);
 * }
 */
#ifndef HELIX_AAC_ARMV5E
static const int cos1sin1tab64[34] PROGMEM = {
	0x40000000, 0x00000000, 0x43103085, 0x0323ecbe, 0x45f704f7, 0x0645e9af, 0x48b2b335, 0x09640837, 
	0x4b418bbe, 0x0c7c5c1e, 0x4da1fab5, 0x0f8cfcbe, 0x4fd288dc, 0x1294062f, 0x51d1dc80, 0x158f9a76, 
	0x539eba45, 0x187de2a7, 0x553805f2, 0x1b5d100a, 0x569cc31b, 0x1e2b5d38, 0x57cc15bc, 0x20e70f32, 
	0x58c542c5, 0x238e7673, 0x5987b08a, 0x261feffa, 0x5a12e720, 0x2899e64a, 0x5a6690ae, 0x2afad269, 
	0x5a82799a, 0x2d413ccd,
};
#endif

/**************************************************************************************
 * Function:    PreMultiply64
 *
 * Description: pre-twiddle stage of 64-point DCT-IV
 *
 * Inputs:      buffer of 64 samples
 *
 * Outputs:     processed samples in same buffer
 *
 * Return:      none
 *
 * Notes:       minimum 1 GB in, 2 GB out, gains 2 int bits
 *              gbOut = gbIn + 1
 *              output is limited to sqrt(2)/2 plus GB in full GB
 *              uses 3-mul, 3-add butterflies instead of 4-mul, 2-add
 **************************************************************************************/
#ifdef HELIX_AAC_ARMV5E
/* same as below with 16-bit coefficients (cos4sin4tab64_16) and smulw */
static void PreMultiply64(int *zbuf1)
{
	int i, ar1, ai1, ar2, ai2, t;
	int *zbuf2 = zbuf1 + 64 - 1;
	const unsigned int *csptr = cos4sin4tab64_16;

	for (i = 64 >> 2; i != 0; i--) {
		unsigned int wa = *csptr++, wb = *csptr++, wc = *csptr++;
		ar1 = *(zbuf1 + 0);
		ai2 = *(zbuf1 + 1);
		ai1 = *(zbuf2 + 0);
		ar2 = *(zbuf2 - 1);

		t = SMULWT(ar1 + ai1, wa);
		*zbuf1++ = SMULWB(ar1, wc) + t;	/* cos*ar1 + sin*ai1 */
		*zbuf1++ = SMULWB(ai1, wa) - t;	/* cos*ai1 - sin*ar1 */

		t = SMULWT(ar2 + ai2, wb);
		*zbuf2-- = SMULWB(ai2, wb) - t;	/* cos*ai2 - sin*ar2 */
		*zbuf2-- = SMULWT(ar2, wc) + t;	/* cos*ar2 + sin*ai2 */
	}
}
#else
static void PreMultiply64(int *zbuf1)
{
	int i, ar1, ai1, ar2, ai2, z1, z2;
	int t, cms2, cps2a, sin2a, cps2b, sin2b;
	int *zbuf2;
	const int *csptr;

	zbuf2 = zbuf1 + 64 - 1;
	csptr = cos4sin4tab64;

	/* whole thing should fit in registers - verify that compiler does this */
	for (i = 64 >> 2; i != 0; i--) {
		/* cps2 = (cos+sin), sin2 = sin, cms2 = (cos-sin) */
		cps2a = *csptr++;	
		sin2a = *csptr++;
		cps2b = *csptr++;	
		sin2b = *csptr++;

		ar1 = *(zbuf1 + 0);
		ai2 = *(zbuf1 + 1);
		ai1 = *(zbuf2 + 0);
		ar2 = *(zbuf2 - 1);

		/* gain 2 ints bit from MULSHIFT32 by Q30
		 * max per-sample gain (ignoring implicit scaling) = MAX(sin(angle)+cos(angle)) = 1.414
		 * i.e. gain 1 GB since worst case is sin(angle) = cos(angle) = 0.707 (Q30), gain 2 from
		 *   extra sign bits, and eat one in adding
		 */
		t  = MULSHIFT32(sin2a, ar1 + ai1);
		z2 = MULSHIFT32(cps2a, ai1) - t;
		cms2 = cps2a - 2*sin2a;
		z1 = MULSHIFT32(cms2, ar1) + t;
		*zbuf1++ = z1;	/* cos*ar1 + sin*ai1 */
		*zbuf1++ = z2;	/* cos*ai1 - sin*ar1 */

		t  = MULSHIFT32(sin2b, ar2 + ai2);
		z2 = MULSHIFT32(cps2b, ai2) - t;
		cms2 = cps2b - 2*sin2b;
		z1 = MULSHIFT32(cms2, ar2) + t;
		*zbuf2-- = z2;	/* cos*ai2 - sin*ar2 */
		*zbuf2-- = z1;	/* cos*ar2 + sin*ai2 */
	}
}
#endif

/**************************************************************************************
 * Function:    PostMultiply64
 *
 * Description: post-twiddle stage of 64-point type-IV DCT
 *
 * Inputs:      buffer of 64 samples
 *              number of output samples to calculate
 *
 * Outputs:     processed samples in same buffer
 *
 * Return:      none
 *
 * Notes:       minimum 1 GB in, 2 GB out, gains 2 int bits
 *              gbOut = gbIn + 1
 *              output is limited to sqrt(2)/2 plus GB in full GB
 *              nSampsOut is rounded up to next multiple of 4, since we calculate
 *                4 samples per loop
 **************************************************************************************/
#ifdef HELIX_AAC_ARMV5E
/* same as below with 16-bit coefficients (cos1sin1tab64_16) and smulw */
static void PostMultiply64(int *fft1, int nSampsOut)
{
	int i, ar1, ai1, ar2, ai2, t;
	int *fft2 = fft1 + 64 - 1;
	const unsigned int *csptr = cos1sin1tab64_16;
	unsigned int w = *csptr++, cm = *csptr++;

	for (i = (nSampsOut + 3) >> 2; i != 0; i--) {
		ar1 = *(fft1 + 0);
		ai1 = *(fft1 + 1);
		ar2 = *(fft2 - 1);
		ai2 = *(fft2 + 0);

		t = SMULWT(ar1 + ai1, w);
		*fft2-- = t - SMULWB(ai1, w);
		*fft1++ = t + SMULWB(ar1, cm);

		w = *csptr++;
		cm = *csptr++;
		ai2 = -ai2;
		t = SMULWT(ar2 + ai2, w);
		*fft2-- = t - SMULWB(ai2, w);
		*fft1++ = t + SMULWB(ar2, cm);
	}
}
#else
static void PostMultiply64(int *fft1, int nSampsOut)
{
	int i, ar1, ai1, ar2, ai2;
	int t, cms2, cps2, sin2;
	int *fft2;
	const int *csptr;

	csptr = cos1sin1tab64;
	fft2 = fft1 + 64 - 1;

	/* load coeffs for first pass
	 * cps2 = (cos+sin)/2, sin2 = sin/2, cms2 = (cos-sin)/2
	 */
	cps2 = *csptr++;
	sin2 = *csptr++;
	cms2 = cps2 - 2*sin2;

	for (i = (nSampsOut + 3) >> 2; i != 0; i--) {
		ar1 = *(fft1 + 0);
		ai1 = *(fft1 + 1);
		ar2 = *(fft2 - 1);
		ai2 = *(fft2 + 0);

		/* gain 2 int bits (multiplying by Q30), max gain = sqrt(2) */
		t = MULSHIFT32(sin2, ar1 + ai1);
		*fft2-- = t - MULSHIFT32(cps2, ai1);
		*fft1++ = t + MULSHIFT32(cms2, ar1);

		cps2 = *csptr++;
		sin2 = *csptr++;

		ai2 = -ai2;
		t = MULSHIFT32(sin2, ar2 + ai2);
		*fft2-- = t - MULSHIFT32(cps2, ai2);
		cms2 = cps2 - 2*sin2;
		*fft1++ = t + MULSHIFT32(cms2, ar2);
	}
}
#endif

/**************************************************************************************
 * Function:    QMFAnalysisConv
 *
 * Description: convolution kernel for analysis QMF 
 *
 * Inputs:      pointer to coefficient table, reordered for sequential access
 *              delay buffer of size 32*10 = 320 real-valued PCM samples
 *              index for delay ring buffer (range = [0, 9])
 *
 * Outputs:     64 consecutive 32-bit samples
 *
 * Return:      none
 *
 * Notes:       this is carefully written to be efficient on ARM
 *              use the assembly code version in sbrqmfak.s when building for ARM!
 **************************************************************************************/
// #if (defined (__arm) && defined (__ARMCC_VERSION)) || (defined (_WIN32) && defined (_WIN32_WCE) && defined (ARM)) || (defined(__GNUC__) && defined(__arm__)) || defined(ARDUINO)
// #ifdef __cplusplus
// extern "C"
// #endif
// void QMFAnalysisConv(int *cTab, int *delay, int dIdx, int *uBuf);
// #else
void QMFAnalysisConv(int *cTab, int *delay, int dIdx, int *uBuf)
{
	int k, dOff;
	int *cPtr0, *cPtr1;
	U64 u64lo, u64hi;

	dOff = dIdx*32 + 31;
	cPtr0 = cTab;
	cPtr1 = cTab + 33*5 - 1;

	/* special first pass since we need to flip sign to create cTab[384], cTab[512] */
	u64lo.w64 = 0;
	u64hi.w64 = 0;
	u64lo.w64 = MADD64(u64lo.w64,  *cPtr0++,   delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
	u64hi.w64 = MADD64(u64hi.w64,  *cPtr0++,   delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
	u64lo.w64 = MADD64(u64lo.w64,  *cPtr0++,   delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
	u64hi.w64 = MADD64(u64hi.w64,  *cPtr0++,   delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
	u64lo.w64 = MADD64(u64lo.w64,  *cPtr0++,   delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
	u64hi.w64 = MADD64(u64hi.w64,  *cPtr1--,   delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
	u64lo.w64 = MADD64(u64lo.w64, -(*cPtr1--), delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
	u64hi.w64 = MADD64(u64hi.w64,  *cPtr1--,   delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
	u64lo.w64 = MADD64(u64lo.w64, -(*cPtr1--), delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
	u64hi.w64 = MADD64(u64hi.w64,  *cPtr1--,   delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}

	uBuf[0]  = u64lo.r.hi32;
	uBuf[32] = u64hi.r.hi32;
	uBuf++;
	dOff--;

	/* max gain for any sample in uBuf, after scaling by cTab, ~= 0.99 
	 * so we can just sum the uBuf values with no overflow problems
	 */
	for (k = 1; k <= 31; k++) {
		u64lo.w64 = 0;
		u64hi.w64 = 0;
		u64lo.w64 = MADD64(u64lo.w64, *cPtr0++, delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
		u64hi.w64 = MADD64(u64hi.w64, *cPtr0++, delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
		u64lo.w64 = MADD64(u64lo.w64, *cPtr0++, delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
		u64hi.w64 = MADD64(u64hi.w64, *cPtr0++, delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
		u64lo.w64 = MADD64(u64lo.w64, *cPtr0++, delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
		u64hi.w64 = MADD64(u64hi.w64, *cPtr1--, delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
		u64lo.w64 = MADD64(u64lo.w64, *cPtr1--, delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
		u64hi.w64 = MADD64(u64hi.w64, *cPtr1--, delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
		u64lo.w64 = MADD64(u64lo.w64, *cPtr1--, delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}
		u64hi.w64 = MADD64(u64hi.w64, *cPtr1--, delay[dOff]);	dOff -= 32; if (dOff < 0) {dOff += 320;}

		uBuf[0]  = u64lo.r.hi32;
		uBuf[32] = u64hi.r.hi32;
		uBuf++;
		dOff--;
	}
}
//#endif

/* QMFAnalysis and QMFAnalysisLP: new PCM into the delay line, prototype window, reordered window output in tBuf */
static void QMFAnalysisWindow(int *inbuf, int *delay, int *XBuf, int *tBuf, int fBitsIn, int *delayIdx)
{
	int n, y, shift;
	int *delayPtr;
#ifndef HELIX_AAC_ARM_ASM
	int *uBuf;

	uBuf = XBuf;		/* first 64 samples */
#else
	(void)XBuf;
#endif

	/* overwrite oldest PCM with new PCM
	 * delay[n] has 1 GB after shifting (either << or >>)
	 */
#ifdef HELIX_AAC_ARM_ASM
	delayPtr = delay + (*delayIdx + NUM_QMF_DELAY_BUFS - 1) * 32;
#else
	delayPtr = delay + (*delayIdx * 32);
#endif
	if (fBitsIn > FBITS_IN_QMFA) {
		shift = MIN(fBitsIn - FBITS_IN_QMFA, 31);
		for (n = 32; n != 0; n--) {
			y = (*inbuf) >> shift;
			inbuf++;
			*delayPtr++ = y;
		}
	} else {
		shift = MIN(FBITS_IN_QMFA - fBitsIn, 30);
		for (n = 32; n != 0; n--) {
			y = *inbuf++;
			CLIP_2N_SHIFT30(y, shift);
			*delayPtr++ = y;
		}
	}
	
#ifdef HELIX_AAC_ARM_ASM
	if (*delayIdx > 0) {
		int *src = delayPtr - 32, *dst = delay + (*delayIdx - 1) * 32;
		for (n = 0; n < 32; n++)
			dst[n] = src[n];
	}
	QMFAnalysisConvReorder(cTabA16, delayPtr - 1, tBuf);
#else
	QMFAnalysisConv((int *)cTabA, delay, *delayIdx, uBuf);
	
	/* uBuf has at least 2 GB right now (1 from clipping to Q(FBITS_IN_QMFA), one from
	 *   the scaling by cTab (MULSHIFT32(*delayPtr--, *cPtr++), with net gain of < 1.0)
	 * TODO - fuse with QMFAnalysisConv to avoid separate reordering
	 */
    tBuf[2*0 + 0] = uBuf[0];
    tBuf[2*0 + 1] = uBuf[1];
    for (n = 1; n < 31; n++) {
        tBuf[2*n + 0] = -uBuf[64-n];
        tBuf[2*n + 1] =  uBuf[n+1];
    }
    tBuf[2*31 + 1] =  uBuf[32];
    tBuf[2*31 + 0] = -uBuf[33];
#endif

	*delayIdx = (*delayIdx == NUM_QMF_DELAY_BUFS - 1 ? 0 : *delayIdx + 1);
}

/**************************************************************************************
 * Function:    QMFAnalysis
 *
 * Description: 32-subband analysis QMF (4.6.18.4.1)
 *
 * Inputs:      32 consecutive samples of decoded 32-bit PCM, format = Q(fBitsIn)
 *              delay buffer of size 32*10 = 320 PCM samples
 *              number of fraction bits in input PCM
 *              index for delay ring buffer (range = [0, 9])
 *              number of subbands to calculate (range = [0, 32])
 *
 * Outputs:     qmfaBands complex subband samples, format = Q(FBITS_OUT_QMFA)
 *              updated delay buffer
 *              updated delay index
 *
 * Return:      guard bit mask
 *
 * Notes:       output stored as RE{X0}, IM{X0}, RE{X1}, IM{X1}, ... RE{X31}, IM{X31}
 *              output stored in int buffer of size 64*2 = 128
 *                (zero-filled from XBuf[2*qmfaBands] to XBuf[127])
 **************************************************************************************/
int QMFAnalysis(int *inbuf, int *delay, int *XBuf, int fBitsIn, int *delayIdx, int qmfaBands)
{
	int n, gbMask;
	int *tBuf;

	/* use XBuf[128] as temp buffer for reordering */
	tBuf = XBuf + 64;	/* second 64 samples */
	QMFAnalysisWindow(inbuf, delay, XBuf, tBuf, fBitsIn, delayIdx);

	/* fast in-place DCT-IV - only need 2*qmfaBands output samples */
	PreMultiply64(tBuf);	/* 2 GB in, 3 GB out */
	FFT32C(tBuf);			/* 3 GB in, 1 GB out */
	PostMultiply64(tBuf, qmfaBands*2);	/* 1 GB in, 2 GB out */

	/* TODO - roll into PostMultiply (if enough registers) */
	gbMask = 0;
	for (n = 0; n < qmfaBands; n++) {
		XBuf[2*n+0] =  tBuf[ n + 0];	/* implicit scaling of 2 in our output Q format */
		gbMask |= FASTABS(XBuf[2*n+0]);
		XBuf[2*n+1] = -tBuf[63 - n];
		gbMask |= FASTABS(XBuf[2*n+1]);
	}

	/* fill top section with zeros for HF generation */
	for (    ; n < 64; n++) {
		XBuf[2*n+0] = 0;
		XBuf[2*n+1] = 0;
	}

	/* minimum of 2 GB in output */
	return gbMask;
}

#ifdef HELIX_AAC_SBR_LP
/* x * cos(a) + y * sin(a) and x * sin(a) - y * cos(a), each halved like MULSHIFT32 by Q31 */
static __inline void RotateLP(int x, int y, int m, const int (*tw)[2], const unsigned int *tw16, int *c, int *s)
{
#ifdef HELIX_AAC_ARMV5E
	(void)tw;
	*c = SMULWB(x, tw16[m]) + SMULWT(y, tw16[m]);
	*s = SMULWT(x, tw16[m]) - SMULWB(y, tw16[m]);
#else
	(void)tw16;
	*c = MULSHIFT32(x, tw[m][0]) + MULSHIFT32(y, tw[m][1]);
	*s = MULSHIFT32(x, tw[m][1]) - MULSHIFT32(y, tw[m][0]);
#endif
}

#ifdef HELIX_AAC_ARMV5E
#define ANA_TW_16	sbrLPAnaTw_16
#define SYN_TW1_16	sbrLPSynTw1_16
#define SYN_TW2_16	sbrLPSynTw2_16
#else
#define ANA_TW_16	0
#define SYN_TW1_16	0
#define SYN_TW2_16	0
#endif

/**************************************************************************************
 * Function:    QMFAnalysisLP
 *
 * Description: real-valued (low power) 32-channel analysis QMF (ISO/IEC 14496-3 4.6.18.4,
 *                3GPP TS 26.410 sbrForwardModulationLP)
 *
 * Inputs:      as QMFAnalysis
 *
 * Outputs:     RE{X0}, 0, RE{X1}, 0, ... with the scale of QMFAnalysis:
 *                X(k) = 1/128 * sum(u(n) * cos(pi * (k + 0.5) * (n - 48) / 32))
 *
 * Return:      guard bit mask
 **************************************************************************************/
int QMFAnalysisLP(int *inbuf, int *delay, int *XBuf, int fBitsIn, int *delayIdx, int qmfaBands)
{
	int k, m, gbMask;
	int v[33], z[64];
	int *tBuf;

	tBuf = XBuf + 64;
	QMFAnalysisWindow(inbuf, delay, XBuf, tBuf, fBitsIn, delayIdx);

	/* fold the window output u(n) around n = 48, read through the DCT-IV order of tBuf
	 *   (u(0) = t[0], u(1) = t[1], u(n + 1) = t[2n + 1], u(64 - n) = -t[2n], u(32) = t[63], u(33) = -t[62]):
	 *   v(0) = u(48), v(m) = u(48 - m) + u(48 + m) for m < 16, v(m) = u(48 - m) - u(m - 16) above; 1 GB
	 */
	v[0] = -tBuf[32];
	for (m = 1; m < 16; m++)
		v[m] = -tBuf[32 + 2*m] - tBuf[32 - 2*m];
	v[16] = tBuf[63] - tBuf[0];
	for (m = 17; m < 32; m++)
		v[m] = tBuf[95 - 2*m] - tBuf[2*m - 33];
	v[32] = 0;

	/* DCT-III with FFT32C (Makhoul): y(k) = sum(v(m) * cos(pi * m * (2k + 1) / 64)) with
	 *   y(2n) = RE{FFT(P)(n)} / 2, y(2n + 1) = RE{FFT(P)(31 - n)} / 2,
	 *   P(m) = (v(m) + i * v(32 - m)) * exp(-i * pi * m / 64), P(0) = 2 * v(0);
	 *   FFT32C gets P / 8 (3 GB) and returns FFT / 8, so X = y / 128 = RE{FFT32C(P / 8)} / 4
	 */
	z[0] = v[0] >> 2;
	z[1] = 0;
	for (m = 1; m < 32; m++) {
		int c, s;

		RotateLP(v[m], v[32 - m], m, sbrLPAnaTw, ANA_TW_16, &c, &s);	/* half of P(m) = (c, -s) */
		z[2*m + 0] = c >> 2;
		z[2*m + 1] = -s >> 2;
	}
	FFT32C(z);

	gbMask = 0;
	for (k = 0; k < qmfaBands; k++) {
		int n = (k & 1) ? 31 - (k >> 1) : (k >> 1);

		XBuf[2*k + 0] = z[2*n] >> 2;
		XBuf[2*k + 1] = 0;
		gbMask |= FASTABS(XBuf[2*k + 0]);
	}
	for (     ; k & 3; k++) {
		XBuf[2*k + 0] = 0;
		XBuf[2*k + 1] = 0;
	}
	for (     ; k < 64; k += 4) {
		XBuf[2*k + 0] = XBuf[2*k + 1] = XBuf[2*k + 2] = XBuf[2*k + 3] = 0;
		XBuf[2*k + 4] = XBuf[2*k + 5] = XBuf[2*k + 6] = XBuf[2*k + 7] = 0;
	}

	return gbMask;
}
#endif

/* lose FBITS_LOST_DCT4_64 in DCT4, gain 6 for implicit scaling by 1/64, lose 1 for cTab multiply (Q31) */
#define FBITS_OUT_QMFS	(FBITS_IN_QMFS - FBITS_LOST_DCT4_64 + 6 - 1)
#define RND_VAL			(1 << (FBITS_OUT_QMFS-1))

/**************************************************************************************
 * Function:    QMFSynthesisConv
 *
 * Description: final convolution kernel for synthesis QMF 
 *
 * Inputs:      pointer to coefficient table, reordered for sequential access
 *              delay buffer of size 64*10 = 640 complex samples (1280 ints)
 *              index for delay ring buffer (range = [0, 9])
 *              number of QMF subbands to process (range = [0, 64])
 *              number of channels
 *
 * Outputs:     64 consecutive 16-bit PCM samples, interleaved by factor of nChans
 *
 * Return:      none
 *
 * Notes:       this is carefully written to be efficient on ARM
 *              use the assembly code version in sbrqmfsk.s when building for ARM!
 **************************************************************************************/
// #if (defined (__arm) && defined (__ARMCC_VERSION)) || (defined (_WIN32) && defined (_WIN32_WCE) && defined (ARM)) || (defined(__GNUC__) && defined(__arm__)) || (defined(ARDUINO))
// #ifdef __cplusplus
// extern "C"
// #endif
// void QMFSynthesisConv(int *cPtr, int *delay, int dIdx, short *outbuf, int nChans);
// #else
#ifdef HELIX_AAC_ARM_ASM
_Static_assert(FBITS_OUT_QMFS == 3, "sbrqmf_arm.S assumes FBITS_OUT_QMFS == 3");
void QMFSynthesisConv(int *cPtr, int *delay, int dIdx, short *outbuf, int nChans);
void QMFSynthesisConvStereo(const unsigned int *cTab16, const int *slotL, const int *slotR, short *outbuf);
#else
void QMFSynthesisConv(int *cPtr, int *delay, int dIdx, short *outbuf, int nChans)
{
	int k, dOff0, dOff1;
	U64 sum64;

	dOff0 = (dIdx)*128;
	dOff1 = dOff0 - 1;
	if (dOff1 < 0)
		dOff1 += 1280;

	/* scaling note: total gain of coefs (cPtr[0]-cPtr[9] for any k) is < 2.0, so 1 GB in delay values is adequate */
	for (k = 0; k <= 63; k++) {
		sum64.w64 = 0;
		sum64.w64 = MADD64(sum64.w64, *cPtr++, delay[dOff0]);	dOff0 -= 256; if (dOff0 < 0) {dOff0 += 1280;}
		sum64.w64 = MADD64(sum64.w64, *cPtr++, delay[dOff1]);	dOff1 -= 256; if (dOff1 < 0) {dOff1 += 1280;}
		sum64.w64 = MADD64(sum64.w64, *cPtr++, delay[dOff0]);	dOff0 -= 256; if (dOff0 < 0) {dOff0 += 1280;}
		sum64.w64 = MADD64(sum64.w64, *cPtr++, delay[dOff1]);	dOff1 -= 256; if (dOff1 < 0) {dOff1 += 1280;}
		sum64.w64 = MADD64(sum64.w64, *cPtr++, delay[dOff0]);	dOff0 -= 256; if (dOff0 < 0) {dOff0 += 1280;}
		sum64.w64 = MADD64(sum64.w64, *cPtr++, delay[dOff1]);	dOff1 -= 256; if (dOff1 < 0) {dOff1 += 1280;}
		sum64.w64 = MADD64(sum64.w64, *cPtr++, delay[dOff0]);	dOff0 -= 256; if (dOff0 < 0) {dOff0 += 1280;}
		sum64.w64 = MADD64(sum64.w64, *cPtr++, delay[dOff1]);	dOff1 -= 256; if (dOff1 < 0) {dOff1 += 1280;}
		sum64.w64 = MADD64(sum64.w64, *cPtr++, delay[dOff0]);	dOff0 -= 256; if (dOff0 < 0) {dOff0 += 1280;}
		sum64.w64 = MADD64(sum64.w64, *cPtr++, delay[dOff1]);	dOff1 -= 256; if (dOff1 < 0) {dOff1 += 1280;}

		dOff0++;
		dOff1--;
		*outbuf = CLIPTOSHORT((sum64.r.hi32 + RND_VAL) >> FBITS_OUT_QMFS);
		outbuf += nChans;
	}
}
#endif
//#endif

#ifdef HELIX_AAC_ARMV5E
static __inline void LoadBand(const int *in, int j, int qmfsBands, int *re, int *im)
{
	if (j < qmfsBands) {
		*re = in[2*j];
		*im = in[2*j + 1];
	} else {
		*re = *im = 0;
	}
}

/* QMFSynthesis input reordering (tLo[j] = re of band j, tHi[63 - j] = im of band j) fused with PreMultiply64 of both
 * halves: bands are read straight from inbuf, bands from qmfsBands up are zero */
#define PREMUL_SYNTH(re0, im0, re1, im1, re62, im62, re63, im63) do { \
	int t; \
	t = SMULWT((re0) + (re63), wa); \
	tLo[2*i] = SMULWB((re0), wc) + t; \
	tLo[2*i + 1] = SMULWB((re63), wa) - t; \
	t = SMULWT((re62) + (re1), wb); \
	tLo[63 - 2*i] = SMULWB((re1), wb) - t; \
	tLo[62 - 2*i] = SMULWT((re62), wc) + t; \
	t = SMULWT((im63) + (im0), wa); \
	tHi[2*i] = SMULWB((im63), wc) + t; \
	tHi[2*i + 1] = SMULWB((im0), wa) - t; \
	t = SMULWT((im1) + (im62), wb); \
	tHi[63 - 2*i] = SMULWB((im62), wb) - t; \
	tHi[62 - 2*i] = SMULWT((im1), wc) + t; \
} while (0)

static void PreMultiplySynth(const int *inbuf, int *tLo, int qmfsBands)
{
	int *tHi = tLo + 64;
	const unsigned int *csptr = cos4sin4tab64_16;
	int i;

	for (i = 0; i < 16; i++) {
		unsigned int wa = *csptr++, wb = *csptr++, wc = *csptr++;
		const int *lo = inbuf + 4*i;			/* bands 2i, 2i + 1 */
		const int *hi = inbuf + 2*(62 - 2*i);	/* bands 62 - 2i, 63 - 2i */

		if (63 - 2*i < qmfsBands) {
			PREMUL_SYNTH(lo[0], lo[1], lo[2], lo[3], hi[0], hi[1], hi[2], hi[3]);
		} else if (62 - 2*i >= qmfsBands && 2*i + 1 < qmfsBands) {
			/* upper pair above the SBR range: zero */
			int t;
			t = SMULWT(lo[0], wa);
			tLo[2*i] = SMULWB(lo[0], wc) + t;
			tLo[2*i + 1] = -t;
			t = SMULWT(lo[2], wb);
			tLo[63 - 2*i] = SMULWB(lo[2], wb) - t;
			tLo[62 - 2*i] = t;
			t = SMULWT(lo[1], wa);
			tHi[2*i] = t;
			tHi[2*i + 1] = SMULWB(lo[1], wa) - t;
			t = SMULWT(lo[3], wb);
			tHi[63 - 2*i] = -t;
			tHi[62 - 2*i] = SMULWT(lo[3], wc) + t;
		} else {
			int re0, im0, re1, im1, re62, im62, re63, im63;
			LoadBand(inbuf, 2*i, qmfsBands, &re0, &im0);
			LoadBand(inbuf, 2*i + 1, qmfsBands, &re1, &im1);
			LoadBand(inbuf, 62 - 2*i, qmfsBands, &re62, &im62);
			LoadBand(inbuf, 63 - 2*i, qmfsBands, &re63, &im63);
			PREMUL_SYNTH(re0, im0, re1, im1, re62, im62, re63, im63);
		}
	}
}

#endif
static __inline void StoreDelay(int *delay, int off, int v)
{
	delay[off] = v;
#ifdef HELIX_AAC_ARM_ASM
	delay[NUM_QMF_DELAY_BUFS*128 + off] = v;	/* the delay buffer is mirrored for sbrqmf_arm.S */
#endif
}

#ifdef HELIX_AAC_ARMV5E

/* PostMultiply64 of the DCT-IV halves at delay + dIdx*128 fused with the butterflies that write them back in place:
 * an iteration yields positions n = i and n = 31 - i of both halves */
static void PostMultiplySynth(int *delay, int dIdx)
{
	int *lo = delay + dIdx*128, *hi = lo + 64;
	int off = dIdx*128;
	const unsigned int *csptr = cos1sin1tab64_16;
	unsigned int w = *csptr++, cm = *csptr++;
	int i;

	for (i = 0; i < 16; i++) {
		int a = 2*i, b = 62 - 2*i;
		int lar1 = lo[a], lai1 = lo[a + 1], lar2 = lo[b], lai2 = -lo[b + 1];
		int har1 = hi[a], hai1 = hi[a + 1], har2 = hi[b], hai2 = -hi[b + 1];
		int t, l0, l1, l62, l63, h0, h1, h62, h63;

		t = SMULWT(lar1 + lai1, w);
		l63 = t - SMULWB(lai1, w);
		l0 = t + SMULWB(lar1, cm);
		t = SMULWT(har1 + hai1, w);
		h63 = t - SMULWB(hai1, w);
		h0 = t + SMULWB(har1, cm);

		w = *csptr++;
		cm = *csptr++;
		t = SMULWT(lar2 + lai2, w);
		l62 = t - SMULWB(lai2, w);
		l1 = t + SMULWB(lar2, cm);
		t = SMULWT(har2 + hai2, w);
		h62 = t - SMULWB(hai2, w);
		h1 = t + SMULWB(har2, cm);

		/* butterflies: a = lo, b = hi with the odd sample negated */
		StoreDelay(delay, off + a, h0 - l0);
		StoreDelay(delay, off + a + 1, -h1 - l1);
		StoreDelay(delay, off + 64 + a, h0 + l0);
		StoreDelay(delay, off + 64 + a + 1, -h1 + l1);
		StoreDelay(delay, off + b, h62 - l62);
		StoreDelay(delay, off + b + 1, -h63 - l63);
		StoreDelay(delay, off + 64 + b, h62 + l62);
		StoreDelay(delay, off + 64 + b + 1, -h63 + l63);
	}
}

#endif
/**************************************************************************************
 * Function:    QMFSynthesis
 *
 * Description: 64-subband synthesis QMF (4.6.18.4.2)
 *
 * Inputs:      64 consecutive complex subband QMF samples, format = Q(FBITS_IN_QMFS)
 *              delay buffer of size 64*10 = 640 complex samples (1280 ints)
 *              index for delay ring buffer (range = [0, 9])
 *              number of QMF subbands to process (range = [0, 64])
 *              number of channels
 *
 * Outputs:     64 consecutive 16-bit PCM samples, interleaved by factor of nChans
 *              updated delay buffer
 *              updated delay index
 *
 * Return:      none
 *
 * Notes:       assumes MIN_GBITS_IN_QMFS guard bits in input, either from
 *                QMFAnalysis (if upsampling only) or from MapHF (if SBR on)
 **************************************************************************************/
/* everything of the synthesis QMF up to the final convolution: the new slot of the delay buffer */
static void QMFSynthesisDCT(int *inbuf, int *delay, int dIdx, int qmfsBands)
{
#ifndef HELIX_AAC_ARMV5E
	int n, a0, a1, b0, b1, dOff0, dOff1;
#endif
	int *tBufLo, *tBufHi;

	tBufLo = delay + dIdx*128 + 0;
	tBufHi = delay + dIdx*128 + 127;

#ifdef HELIX_AAC_ARMV5E
	/* reorder into the DCT-IV halves (re ascending, im descending) fused with PreMultiply64 */
	PreMultiplySynth(inbuf, tBufLo, qmfsBands);
	tBufHi = tBufLo + 64;
#else
	/* reorder inputs to DCT-IV, only use first qmfsBands (complex) samples 
	 * TODO - fuse with PreMultiply64 to avoid separate reordering steps
	 */
    for (n = 0; n < qmfsBands >> 1; n++) {
		a0 = *inbuf++;
		b0 = *inbuf++;
		a1 = *inbuf++;
		b1 = *inbuf++;
		*tBufLo++ = a0;
        *tBufLo++ = a1;
        *tBufHi-- = b0;
        *tBufHi-- = b1;
    }
	if (qmfsBands & 0x01) {
		a0 = *inbuf++;
		b0 = *inbuf++;
		*tBufLo++ = a0;
        *tBufHi-- = b0;
        *tBufLo++ = 0;
		*tBufHi-- = 0;
		n++;
	}
    for (     ; n < 32; n++) {
		*tBufLo++ = 0;
        *tBufHi-- = 0;
        *tBufLo++ = 0;
        *tBufHi-- = 0;
	}

	tBufLo = delay + dIdx*128 + 0;
	tBufHi = delay + dIdx*128 + 64;

	/* 2 GB in, 3 GB out */
	PreMultiply64(tBufLo);
	PreMultiply64(tBufHi);

#endif

	/* 3 GB in, 1 GB out */
	FFT32C(tBufLo);
	FFT32C(tBufHi);

#ifdef HELIX_AAC_ARMV5E
	/* 1 GB in, 2 GB out: PostMultiply64 of both halves fused with the output butterflies */
	PostMultiplySynth(delay, dIdx);
#else
	/* 1 GB in, 2 GB out */
	PostMultiply64(tBufLo, 64);
	PostMultiply64(tBufHi, 64);

	/* could fuse with PostMultiply64 to avoid separate pass */
	dOff0 = dIdx*128;
	dOff1 = dIdx*128 + 64;
	for (n = 32; n != 0; n--) {
		a0 =  (*tBufLo++);
		a1 =  (*tBufLo++);
		b0 =  (*tBufHi++);
		b1 = -(*tBufHi++);

#ifdef HELIX_AAC_ARM_ASM
		/* the delay buffer is mirrored for sbrqmf_arm.S */
		delay[NUM_QMF_DELAY_BUFS*128 + dOff0] = delay[dOff0] = (b0 - a0);	dOff0++;
		delay[NUM_QMF_DELAY_BUFS*128 + dOff0] = delay[dOff0] = (b1 - a1);	dOff0++;
		delay[NUM_QMF_DELAY_BUFS*128 + dOff1] = delay[dOff1] = (b0 + a0);	dOff1++;
		delay[NUM_QMF_DELAY_BUFS*128 + dOff1] = delay[dOff1] = (b1 + a1);	dOff1++;
#else
		delay[dOff0++] = (b0 - a0);
		delay[dOff0++] = (b1 - a1);
		delay[dOff1++] = (b0 + a0);
		delay[dOff1++] = (b1 + a1);
#endif
	}

#endif
}

#ifdef HELIX_AAC_SBR_LP
/* one step of the split of the real FFT in QMFSynthesisDCTLP, from the FFT32C output Z:
 *   V(m) = (A + B) / 2 - i / 2 * W^m * (A - B), A = Z(m), B = conj(Z(32 - m)), W = exp(-2 pi i / 64);
 *   y(m) = RE{exp(-i pi m / 128) * V(m)} and y(64 - m) = RE{exp(-i pi (64 - m) / 128) * conj(V(m))} are DCT-II / 32,
 *   returned as DCT-II / 64
 */
static __inline void SplitDCTLP(const int *z, int m, int *y, int *y64)
{
	int ar = z[2*(m & 31)], ai = z[2*(m & 31) + 1];
	int br = z[2*((32 - m) & 31)], bi = -z[2*((32 - m) & 31) + 1];
	int tc, ts, vr, vi;

	/* -i / 2 * W^m * (A - B) = (tc, -ts) */
	RotateLP(ai - bi, br - ar, m, sbrLPSynTw1, SYN_TW1_16, &tc, &ts);
	vr = ((ar + br) >> 1) + tc;
	vi = ((ai + bi) >> 1) - ts;
	RotateLP(vr, vi, m, sbrLPSynTw2, SYN_TW2_16, y, y64);
	*y >>= 1;
	*y64 >>= 1;
}

static void QMFSynthesisDCTLP(int *inbuf, int *delay, int dIdx, int qmfsBands)
{
	int m, n, off, y, y64;
	int z[64];

	/* DCT-II of 64 real samples with a 64-point real FFT (Makhoul): v(n) = X(2n), v(63 - n) = X(2n + 1),
	 *   v as 32 complex samples is the FFT32C input; 2 GB in, >> 1 for the 3 GB of FFT32C
	 */
	for (n = 0; 2*n < qmfsBands; n++)
		z[n] = inbuf[4*n] >> 1;
	for (     ; n < 32; n++)
		z[n] = 0;
	for (n = 0; 2*n + 1 < qmfsBands; n++)
		z[63 - n] = inbuf[4*n + 2] >> 1;
	for (     ; n < 32; n++)
		z[63 - n] = 0;
	FFT32C(z);		/* Z = DFT(z) / 8, 1 GB out */

	/* the delay line gets V(j) = y(|j - 32|) for j < 64, V(64 + j) = -y(33 + j) for j < 32, y(95 - j) above */
	off = dIdx*128;
	SplitDCTLP(z, 0, &y, &y64);
	StoreDelay(delay, off + 32, y);
	StoreDelay(delay, off + 95, 0);
	for (m = 1; m < 32; m++) {
		SplitDCTLP(z, m, &y, &y64);
		StoreDelay(delay, off + 32 + m, y);
		StoreDelay(delay, off + 32 - m, y);
		StoreDelay(delay, off + 95 - m, -y64);
		StoreDelay(delay, off + 95 + m, y64);
	}
	SplitDCTLP(z, 32, &y, &y64);
	StoreDelay(delay, off + 0, y);
	StoreDelay(delay, off + 127, y);
}

/**************************************************************************************
 * Function:    QMFSynthesisLP
 *
 * Description: real-valued (low power) 64-channel synthesis QMF (ISO/IEC 14496-3 4.6.18.8,
 *                3GPP TS 26.410 inverseModulationLP); RE{X} of inbuf, same output as QMFSynthesis
 *
 * Notes:       fills the delay line slot QMFSynthesisDCT fills, with
 *                V(j) = 1/64 * sum(X(k) * cos(pi * (k + 0.5) * (j - 32) / 64)),  j = [0, 127]
 *                in the order of QMFSynthesisDCT: V(0..63), then V(127..64)
 **************************************************************************************/
void QMFSynthesisLP(int *inbuf, int *delay, int *delayIdx, int qmfsBands, short *outbuf, int nChans)
{
	int dIdx;

	dIdx = *delayIdx;
	QMFSynthesisDCTLP(inbuf, delay, dIdx, qmfsBands);
#ifdef HELIX_AAC_ARM_ASM
	QMFSynthesisConv((int *)cTabS16, delay, dIdx, outbuf, nChans);
#else
	QMFSynthesisConv((int *)cTabS, delay, dIdx, outbuf, nChans);
#endif
	*delayIdx = (*delayIdx == NUM_QMF_DELAY_BUFS - 1 ? 0 : *delayIdx + 1);
}
#endif

void QMFSynthesis(int *inbuf, int *delay, int *delayIdx, int qmfsBands, short *outbuf, int nChans)
{
	int dIdx = *delayIdx;

	QMFSynthesisDCT(inbuf, delay, dIdx, qmfsBands);
#ifdef HELIX_AAC_ARM_ASM
	QMFSynthesisConv((int *)cTabS16, delay, dIdx, outbuf, nChans);
#else
	QMFSynthesisConv((int *)cTabS, delay, dIdx, outbuf, nChans);
#endif

	*delayIdx = (*delayIdx == NUM_QMF_DELAY_BUFS - 1 ? 0 : *delayIdx + 1);
}

#ifdef HELIX_AAC_ARM_ASM
/* both channels of a stereo slot: one pass over the window coefficients, output interleaved L, R */
void QMFSynthesisStereo(int *inL, int *inR, int *delayL, int *delayIdxL, int *delayR, int *delayIdxR, int qmfsBands, short *outbuf)
{
	int dIdxL = *delayIdxL, dIdxR = *delayIdxR;

	QMFSynthesisDCT(inL, delayL, dIdxL, qmfsBands);
	QMFSynthesisDCT(inR, delayR, dIdxR, qmfsBands);
	QMFSynthesisConvStereo(cTabS16, delayL + dIdxL*128, delayR + dIdxR*128, outbuf);

	*delayIdxL = (dIdxL == NUM_QMF_DELAY_BUFS - 1 ? 0 : dIdxL + 1);
	*delayIdxR = (dIdxR == NUM_QMF_DELAY_BUFS - 1 ? 0 : dIdxR + 1);
}
#endif
