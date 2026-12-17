/* ***** BEGIN LICENSE BLOCK *****  
 * Source last modified: $Id: sbrhfgen.c,v 1.2 2005/05/19 20:45:20 jrecker Exp $ 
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
 * sbrhfgen.c - high frequency generation for SBR
 **************************************************************************************/

#include "sbr.h"
#include "assembly.h"

#define FBITS_LPCOEFS	29	/* Q29 for range of (-4, 4) */
#define MAG_16			(16 * (1 << (32 - (2*(32-FBITS_LPCOEFS)))))		/* i.e. 16 in Q26 format */
#define RELAX_COEF		0x7ffff79c	/* 1.0 / (1.0 + 1e-6), Q31 */

/* newBWTab[prev invfMode][curr invfMode], format = Q31 (table 4.158) 
 * sample file which uses all of these: al_sbr_sr_64_2_fsaac32.aac 
 */
static const int newBWTab[4][4] PROGMEM = {
	{0x00000000, 0x4ccccccd, 0x73333333, 0x7d70a3d7},
	{0x4ccccccd, 0x60000000, 0x73333333, 0x7d70a3d7},
	{0x00000000, 0x60000000, 0x73333333, 0x7d70a3d7},
	{0x00000000, 0x60000000, 0x73333333, 0x7d70a3d7},
};

/**************************************************************************************
 * Function:    CVKernel1
 *
 * Description: kernel of covariance matrix calculation for p01, p11, p12, p22
 *
 * Inputs:      buffer of low-freq samples, starting at time index = 0, 
 *                freq index = patch subband
 *
 * Outputs:     64-bit accumulators for p01re, p01im, p12re, p12im, p11re, p22re
 *                stored in accBuf
 *
 * Return:      none
 *
 * Notes:       this is carefully written to be efficient on ARM
 *              use the assembly code version in sbrcov.s when building for ARM!
 **************************************************************************************/
#if (defined (XXXX__arm) && defined (__ARMCC_VERSION)) || (defined (_WIN32) && defined (_WIN32_WCE) && defined (ARM)) || (defined(__GNUC__) && defined(XXXX__arm__))
#ifdef __cplusplus
extern "C"
#endif
void CVKernel1(int *XBuf, int *accBuf);
#else
void CVKernel1(int *XBuf, int *accBuf)
{
	U64 p01re, p01im, p12re, p12im, p11re, p22re;
	int n, x0re, x0im, x1re, x1im;

	x0re = XBuf[0];
	x0im = XBuf[1];
	XBuf += XBUF_STRIDE;
	x1re = XBuf[0];
	x1im = XBuf[1];
	XBuf += XBUF_STRIDE;

	p01re.w64 = p01im.w64 = 0;
	p12re.w64 = p12im.w64 = 0;
	p11re.w64 = 0;
	p22re.w64 = 0;

	p12re.w64 = MADD64(p12re.w64,  x1re, x0re);
	p12re.w64 = MADD64(p12re.w64,  x1im, x0im);
	p12im.w64 = MADD64(p12im.w64,  x0re, x1im);
	p12im.w64 = MADD64(p12im.w64, -x0im, x1re);
	p22re.w64 = MADD64(p22re.w64,  x0re, x0re);
	p22re.w64 = MADD64(p22re.w64,  x0im, x0im);
	for (n = (NUM_TIME_SLOTS*SAMPLES_PER_SLOT + 6); n != 0; n--) {
		/* 4 input, 3*2 acc, 1 ptr, 1 loop counter = 12 registers (use same for x0im, -x0im) */
		x0re = x1re;
		x0im = x1im;
		x1re = XBuf[0];
		x1im = XBuf[1];

		p01re.w64 = MADD64(p01re.w64,  x1re, x0re);
		p01re.w64 = MADD64(p01re.w64,  x1im, x0im);
		p01im.w64 = MADD64(p01im.w64,  x0re, x1im);
		p01im.w64 = MADD64(p01im.w64, -x0im, x1re);
		p11re.w64 = MADD64(p11re.w64,  x0re, x0re);
		p11re.w64 = MADD64(p11re.w64,  x0im, x0im);

		XBuf += XBUF_STRIDE;
	}
	/* these can be derived by slight changes to account for boundary conditions */
	p12re.w64 += p01re.w64;
	p12re.w64 = MADD64(p12re.w64, x1re, -x0re);
	p12re.w64 = MADD64(p12re.w64, x1im, -x0im);
	p12im.w64 += p01im.w64;
	p12im.w64 = MADD64(p12im.w64, x0re, -x1im);
	p12im.w64 = MADD64(p12im.w64, x0im,  x1re);
	p22re.w64 += p11re.w64;
	p22re.w64 = MADD64(p22re.w64, x0re, -x0re);
	p22re.w64 = MADD64(p22re.w64, x0im, -x0im);

	accBuf[0]  = p01re.r.lo32;	accBuf[1]  = p01re.r.hi32;
	accBuf[2]  = p01im.r.lo32;	accBuf[3]  = p01im.r.hi32;
	accBuf[4]  = p11re.r.lo32;	accBuf[5]  = p11re.r.hi32;
	accBuf[6]  = p12re.r.lo32;	accBuf[7]  = p12re.r.hi32;
	accBuf[8]  = p12im.r.lo32;	accBuf[9]  = p12im.r.hi32;
	accBuf[10] = p22re.r.lo32;	accBuf[11] = p22re.r.hi32;
}
#endif

#ifdef HELIX_AAC_SBR_LP
/* CVKernel1 for low power SBR: real samples, IM{XBuf} = 0 */
static void CVKernel1LP(int *XBuf, int *accBuf)
{
	U64 p01re, p12re, p11re, p22re;
	int n, x0, x1;

	x0 = XBuf[0];
	XBuf += XBUF_STRIDE;
	x1 = XBuf[0];
	XBuf += XBUF_STRIDE;

	p01re.w64 = p11re.w64 = 0;
	p12re.w64 = MADD64(0, x1, x0);
	p22re.w64 = MADD64(0, x0, x0);
	for (n = (NUM_TIME_SLOTS*SAMPLES_PER_SLOT + 6); n != 0; n--) {
		x0 = x1;
		x1 = XBuf[0];
		p01re.w64 = MADD64(p01re.w64, x1, x0);
		p11re.w64 = MADD64(p11re.w64, x0, x0);
		XBuf += XBUF_STRIDE;
	}
	p12re.w64 += p01re.w64;
	p12re.w64 = MADD64(p12re.w64, x1, -x0);
	p22re.w64 += p11re.w64;
	p22re.w64 = MADD64(p22re.w64, x0, -x0);

	accBuf[0]  = p01re.r.lo32;	accBuf[1]  = p01re.r.hi32;
	accBuf[2]  = 0;				accBuf[3]  = 0;
	accBuf[4]  = p11re.r.lo32;	accBuf[5]  = p11re.r.hi32;
	accBuf[6]  = p12re.r.lo32;	accBuf[7]  = p12re.r.hi32;
	accBuf[8]  = 0;				accBuf[9]  = 0;
	accBuf[10] = p22re.r.lo32;	accBuf[11] = p22re.r.hi32;
}
#endif

/**************************************************************************************
 * Function:    CalcCovariance1
 *
 * Description: calculate covariance matrix for p01, p12, p11, p22 (4.6.18.6.2)
 *
 * Inputs:      buffer of low-freq samples, starting at time index 0, 
 *                freq index = patch subband
 *
 * Outputs:     complex covariance elements p01re, p01im, p12re, p12im, p11re, p22re
 *                (p11im = p22im = 0)
 *              format = integer (Q0) * 2^N, with scalefactor N >= 0
 *
 * Return:      scalefactor N
 *
 * Notes:       outputs are normalized to have 1 GB (sign in at least top 2 bits)
 **************************************************************************************/
static int CalcCovariance1(int *XBuf, int *p01reN, int *p01imN, int *p12reN, int *p12imN, int *p11reN, int *p22reN, int lp)
{
	int accBuf[2*6];
	int n, z, s, loShift, hiShift, gbMask;
	U64 p01re, p01im, p12re, p12im, p11re, p22re;

#ifdef HELIX_AAC_SBR_LP
	if (lp)
		CVKernel1LP(XBuf, accBuf);
	else
#else
	(void)lp;
#endif
	CVKernel1(XBuf, accBuf);
	p01re.r.lo32 = accBuf[0];	p01re.r.hi32 = accBuf[1];
	p01im.r.lo32 = accBuf[2];	p01im.r.hi32 = accBuf[3];
	p11re.r.lo32 = accBuf[4];	p11re.r.hi32 = accBuf[5];
	p12re.r.lo32 = accBuf[6];	p12re.r.hi32 = accBuf[7];
	p12im.r.lo32 = accBuf[8];	p12im.r.hi32 = accBuf[9];
	p22re.r.lo32 = accBuf[10];	p22re.r.hi32 = accBuf[11];

	/* 64-bit accumulators now have 2*FBITS_OUT_QMFA fraction bits
	 * want to scale them down to integers (32-bit signed, Q0)
	 *   with scale factor of 2^n, n >= 0
	 * leave 2 GB's for calculating determinant, so take top 30 non-zero bits
	 */
	gbMask  = ((p01re.r.hi32) ^ (p01re.r.hi32 >> 31)) | ((p01im.r.hi32) ^ (p01im.r.hi32 >> 31));
	gbMask |= ((p12re.r.hi32) ^ (p12re.r.hi32 >> 31)) | ((p12im.r.hi32) ^ (p12im.r.hi32 >> 31));
	gbMask |= ((p11re.r.hi32) ^ (p11re.r.hi32 >> 31)) | ((p22re.r.hi32) ^ (p22re.r.hi32 >> 31));
	if (gbMask == 0) {
		s = p01re.r.hi32 >> 31; gbMask  = (p01re.r.lo32 ^ s) - s;
		s = p01im.r.hi32 >> 31; gbMask |= (p01im.r.lo32 ^ s) - s;
		s = p12re.r.hi32 >> 31; gbMask |= (p12re.r.lo32 ^ s) - s;
		s = p12im.r.hi32 >> 31; gbMask |= (p12im.r.lo32 ^ s) - s;
		s = p11re.r.hi32 >> 31; gbMask |= (p11re.r.lo32 ^ s) - s;
		s = p22re.r.hi32 >> 31; gbMask |= (p22re.r.lo32 ^ s) - s;
		z = 32 + CLZ(gbMask);
	} else {
		gbMask  = FASTABS(p01re.r.hi32) | FASTABS(p01im.r.hi32);
		gbMask |= FASTABS(p12re.r.hi32) | FASTABS(p12im.r.hi32);
		gbMask |= FASTABS(p11re.r.hi32) | FASTABS(p22re.r.hi32);
		z = CLZ(gbMask);
	}

	n = 64 - z;	/* number of non-zero bits in bottom of 64-bit word */
	if (n <= 30) {
		loShift = (30 - n);
		*p01reN = p01re.r.lo32 << loShift;	*p01imN = p01im.r.lo32 << loShift;
		*p12reN = p12re.r.lo32 << loShift;	*p12imN = p12im.r.lo32 << loShift;
		*p11reN = p11re.r.lo32 << loShift;	*p22reN = p22re.r.lo32 << loShift;
		return -(loShift + 2*FBITS_OUT_QMFA);
	} else if (n < 32 + 30) {
		loShift = (n - 30);
		hiShift = 32 - loShift;
		*p01reN = (p01re.r.hi32 << hiShift) | (p01re.r.lo32 >> loShift);
		*p01imN = (p01im.r.hi32 << hiShift) | (p01im.r.lo32 >> loShift);
		*p12reN = (p12re.r.hi32 << hiShift) | (p12re.r.lo32 >> loShift);
		*p12imN = (p12im.r.hi32 << hiShift) | (p12im.r.lo32 >> loShift);
		*p11reN = (p11re.r.hi32 << hiShift) | (p11re.r.lo32 >> loShift);
		*p22reN = (p22re.r.hi32 << hiShift) | (p22re.r.lo32 >> loShift);
		return (loShift - 2*FBITS_OUT_QMFA);
	} else {
		hiShift = n - (32 + 30);
		*p01reN = p01re.r.hi32 >> hiShift;	*p01imN = p01im.r.hi32 >> hiShift;
		*p12reN = p12re.r.hi32 >> hiShift;	*p12imN = p12im.r.hi32 >> hiShift;
		*p11reN = p11re.r.hi32 >> hiShift;	*p22reN = p22re.r.hi32 >> hiShift;
		return (32 - 2*FBITS_OUT_QMFA - hiShift);
	}

	return 0;
}

/**************************************************************************************
 * Function:    CVKernel2
 *
 * Description: kernel of covariance matrix calculation for p02
 *
 * Inputs:      buffer of low-freq samples, starting at time index = 0, 
 *                freq index = patch subband
 *
 * Outputs:     64-bit accumulators for p02re, p02im stored in accBuf
 *
 * Return:      none
 *
 * Notes:       this is carefully written to be efficient on ARM
 *              use the assembly code version in sbrcov.s when building for ARM!
 **************************************************************************************/
#if (defined (XXXX__arm) && defined (__ARMCC_VERSION)) || (defined (_WIN32) && defined (_WIN32_WCE) && defined (ARM)) || (defined(__GNUC__) && defined(XXXX__arm__))
#ifdef __cplusplus
extern "C"
#endif
void CVKernel2(int *XBuf, int *accBuf);
#else
void CVKernel2(int *XBuf, int *accBuf)
{
	U64 p02re, p02im;
	int n, x0re, x0im, x1re, x1im, x2re, x2im;

	p02re.w64 = p02im.w64 = 0;

	x0re = XBuf[0];
	x0im = XBuf[1];
	XBuf += XBUF_STRIDE;
	x1re = XBuf[0];
	x1im = XBuf[1];
	XBuf += XBUF_STRIDE;

	for (n = (NUM_TIME_SLOTS*SAMPLES_PER_SLOT + 6); n != 0; n--) {
		/* 6 input, 2*2 acc, 1 ptr, 1 loop counter = 12 registers (use same for x0im, -x0im) */
		x2re = XBuf[0];
		x2im = XBuf[1];

		p02re.w64 = MADD64(p02re.w64,  x2re, x0re);
		p02re.w64 = MADD64(p02re.w64,  x2im, x0im);
		p02im.w64 = MADD64(p02im.w64,  x0re, x2im);
		p02im.w64 = MADD64(p02im.w64, -x0im, x2re);

		x0re = x1re;
		x0im = x1im;
		x1re = x2re;
		x1im = x2im;
		XBuf += XBUF_STRIDE;
	}

	accBuf[0] = p02re.r.lo32;
	accBuf[1] = p02re.r.hi32;
	accBuf[2] = p02im.r.lo32;
	accBuf[3] = p02im.r.hi32;
}
#endif

#ifdef HELIX_AAC_SBR_LP
/* CVKernel2 for low power SBR: real samples, IM{XBuf} = 0 */
static void CVKernel2LP(int *XBuf, int *accBuf)
{
	U64 p02re;
	int n, x0, x1, x2;

	p02re.w64 = 0;
	x0 = XBuf[0];
	XBuf += XBUF_STRIDE;
	x1 = XBuf[0];
	XBuf += XBUF_STRIDE;
	for (n = (NUM_TIME_SLOTS*SAMPLES_PER_SLOT + 6); n != 0; n--) {
		x2 = XBuf[0];
		p02re.w64 = MADD64(p02re.w64, x2, x0);
		x0 = x1;
		x1 = x2;
		XBuf += XBUF_STRIDE;
	}
	accBuf[0] = p02re.r.lo32;
	accBuf[1] = p02re.r.hi32;
	accBuf[2] = 0;
	accBuf[3] = 0;
}
#endif

/**************************************************************************************
 * Function:    CalcCovariance2
 *
 * Description: calculate covariance matrix for p02 (4.6.18.6.2)
 *
 * Inputs:      buffer of low-freq samples, starting at time index = 0, 
 *                freq index = patch subband
 *
 * Outputs:     complex covariance element p02re, p02im
 *              format = integer (Q0) * 2^N, with scalefactor N >= 0
 *
 * Return:      scalefactor N
 *
 * Notes:       outputs are normalized to have 1 GB (sign in at least top 2 bits)
 **************************************************************************************/
static int CalcCovariance2(int *XBuf, int *p02reN, int *p02imN, int lp)
{
	U64 p02re, p02im;
	int n, z, s, loShift, hiShift, gbMask;
	int accBuf[2*2];

#ifdef HELIX_AAC_SBR_LP
	if (lp)
		CVKernel2LP(XBuf, accBuf);
	else
#else
	(void)lp;
#endif
	CVKernel2(XBuf, accBuf);
	p02re.r.lo32 = accBuf[0];
	p02re.r.hi32 = accBuf[1];
	p02im.r.lo32 = accBuf[2];
	p02im.r.hi32 = accBuf[3];

	/* 64-bit accumulators now have 2*FBITS_OUT_QMFA fraction bits
	 * want to scale them down to integers (32-bit signed, Q0)
	 *   with scale factor of 2^n, n >= 0
	 * leave 1 GB for calculating determinant, so take top 30 non-zero bits
	 */
	gbMask  = ((p02re.r.hi32) ^ (p02re.r.hi32 >> 31)) | ((p02im.r.hi32) ^ (p02im.r.hi32 >> 31));
	if (gbMask == 0) {
		s = p02re.r.hi32 >> 31; gbMask  = (p02re.r.lo32 ^ s) - s;
		s = p02im.r.hi32 >> 31; gbMask |= (p02im.r.lo32 ^ s) - s;
		z = 32 + CLZ(gbMask);
	} else {
		gbMask  = FASTABS(p02re.r.hi32) | FASTABS(p02im.r.hi32);
		z = CLZ(gbMask);
	}
	n = 64 - z;	/* number of non-zero bits in bottom of 64-bit word */

	if (n <= 30) {
		loShift = (30 - n);
		*p02reN = p02re.r.lo32 << loShift;	
		*p02imN = p02im.r.lo32 << loShift;
		return -(loShift + 2*FBITS_OUT_QMFA);
	} else if (n < 32 + 30) {
		loShift = (n - 30);
		hiShift = 32 - loShift;
		*p02reN = (p02re.r.hi32 << hiShift) | (p02re.r.lo32 >> loShift);
		*p02imN = (p02im.r.hi32 << hiShift) | (p02im.r.lo32 >> loShift);
		return (loShift - 2*FBITS_OUT_QMFA);
	} else {
		hiShift = n - (32 + 30);
		*p02reN = p02re.r.hi32 >> hiShift;	
		*p02imN = p02im.r.hi32 >> hiShift;
		return (32 - 2*FBITS_OUT_QMFA - hiShift);
	}

	return 0;
}

/**************************************************************************************
 * Function:    CalcLPCoefs
 *
 * Description: calculate linear prediction coefficients for one subband (4.6.18.6.2)
 *
 * Inputs:      buffer of low-freq samples, starting at time index = 0, 
 *                freq index = patch subband
 *              number of guard bits in input sample buffer
 *
 * Outputs:     complex LP coefficients a0re, a0im, a1re, a1im, format = Q29
 *
 * Return:      none
 *
 * Notes:       output coefficients (a0re, a0im, a1re, a1im) clipped to range (-4, 4)
 *              if the comples coefficients have magnitude >= 4.0, they are all
 *                set to 0 (see spec)
 **************************************************************************************/
/* k1: low power SBR only (real samples): the reflection coefficient -p01re / p11re in Q30, clipped to [-1, 1] */
static void CalcLPCoefs(int *XBuf, int *a0re, int *a0im, int *a1re, int *a1im, int *k1, int gb)
{
	int zFlag, n1, n2, nd, d, dInv, tre, tim;
	int p01re, p01im, p02re, p02im, p12re, p12im, p11re, p22re;

	/* pre-scale to avoid overflow - probably never happens in practice (see QMFA)
	 *   max bit growth per accumulator = 38*2 = 76 mul-adds (X * X)
	 *   using 64-bit MADD, so if X has n guard bits, X*X has 2n+1 guard bits
	 *   gain 1 extra sign bit per multiply, so ensure ceil(log2(76/2) / 2) = 3 guard bits on inputs
	 */
	if (gb < 3) {
		nd = 3 - gb;
		for (n1 = (NUM_TIME_SLOTS*SAMPLES_PER_SLOT + 6 + 2); n1 != 0; n1--) {
			XBuf[0] >>= nd;	XBuf[1] >>= nd;
			XBuf += XBUF_STRIDE;
		}
		XBuf -= (XBUF_STRIDE*(NUM_TIME_SLOTS*SAMPLES_PER_SLOT + 6 + 2));
	}
	
	/* calculate covariance elements */
	n1 = CalcCovariance1(XBuf, &p01re, &p01im, &p12re, &p12im, &p11re, &p22re, k1 != 0);
	n2 = CalcCovariance2(XBuf, &p02re, &p02im, k1 != 0);

	/* normalize everything to larger power of 2 scalefactor, call it n1 */
	if (n1 < n2) {
		nd = MIN(n2 - n1, 31);
		p01re >>= nd;	p01im >>= nd;
		p12re >>= nd;	p12im >>= nd;
		p11re >>= nd;	p22re >>= nd;
		n1 = n2;
	} else if (n1 > n2) {
		nd = MIN(n1 - n2, 31);
		p02re >>= nd;	p02im >>= nd;
	}

	/* calculate determinant of covariance matrix (at least 1 GB in pXX) */
	d = MULSHIFT32(p12re, p12re) + MULSHIFT32(p12im, p12im);
	d = MULSHIFT32(d, RELAX_COEF) << 1;
	d = MULSHIFT32(p11re, p22re) - d;
	ASSERT(d >= 0);	/* should never be < 0 */

	zFlag = 0;
	*a0re = *a0im = 0;
	*a1re = *a1im = 0;
	if (d > 0) {
		/* input =   Q31  d    = Q(-2*n1 - 32 + nd) = Q31 * 2^(31 + 2*n1 + 32 - nd)
		 * inverse = Q29  dInv = Q29 * 2^(-31 - 2*n1 - 32 + nd) = Q(29 + 31 + 2*n1 + 32 - nd)
		 *
		 * numerator has same Q format as d, since it's sum of normalized squares
		 * so num * inverse = Q(-2*n1 - 32) * Q(29 + 31 + 2*n1 + 32 - nd)
		 *                  = Q(29 + 31 - nd), drop low 32 in MULSHIFT32
		 *                  = Q(29 + 31 - 32 - nd) = Q(28 - nd)
		 */
		nd = CLZ(d) - 1;
		d <<= nd;
		dInv = InvRNormalized(d);

		/* 1 GB in pXX */
		tre = MULSHIFT32(p01re, p12re) - MULSHIFT32(p01im, p12im) - MULSHIFT32(p02re, p11re);
		tre = MULSHIFT32(tre, dInv);
		tim = MULSHIFT32(p01re, p12im) + MULSHIFT32(p01im, p12re) - MULSHIFT32(p02im, p11re);
		tim = MULSHIFT32(tim, dInv);

		/* if d is extremely small, just set coefs to 0 (would have poor precision anyway) */
		if (nd > 28 || (FASTABS(tre) >> (28 - nd)) >= 4 || (FASTABS(tim) >> (28 - nd)) >= 4) {
			zFlag = 1;
		} else {
			*a1re = tre << (FBITS_LPCOEFS - 28 + nd);	/* i.e. convert Q(28 - nd) to Q(29) */
			*a1im = tim << (FBITS_LPCOEFS - 28 + nd);
		}
	}

	if (k1) {
		if (p11re <= 0)
			*k1 = 0;
		else if (FASTABS(p01re) >= p11re)
			*k1 = (p01re > 0 ? -(1 << 30) : (1 << 30));
		else
			*k1 = -MULSHIFT32(p01re, InvRNormalized(p11re << (CLZ(p11re) - 1))) << (CLZ(p11re) - 1 + 2);
	}

	if (p11re) {
		/* input =   Q31  p11re = Q(-n1 + nd) = Q31 * 2^(31 + n1 - nd)
		 * inverse = Q29  dInv  = Q29 * 2^(-31 - n1 + nd) = Q(29 + 31 + n1 - nd)
		 *
		 * numerator is Q(-n1 - 3)
		 * so num * inverse = Q(-n1 - 3) * Q(29 + 31 + n1 - nd)
		 *                  = Q(29 + 31 - 3 - nd), drop low 32 in MULSHIFT32
		 *                  = Q(29 + 31 - 3 - 32 - nd) = Q(25 - nd)
		 */
		nd = CLZ(p11re) - 1;	/* assume positive */
		p11re <<= nd;
		dInv = InvRNormalized(p11re);

		/* a1re, a1im = Q29, so scaled by (n1 + 3) */
		tre = (p01re >> 3) + MULSHIFT32(p12re, *a1re) + MULSHIFT32(p12im, *a1im);
		tre = -MULSHIFT32(tre, dInv);
		tim = (p01im >> 3) - MULSHIFT32(p12im, *a1re) + MULSHIFT32(p12re, *a1im);
		tim = -MULSHIFT32(tim, dInv);

		if (nd > 25 || (FASTABS(tre) >> (25 - nd)) >= 4 || (FASTABS(tim) >> (25 - nd)) >= 4) {
			zFlag = 1;
		} else {
			*a0re = tre << (FBITS_LPCOEFS - 25 + nd);	/* i.e. convert Q(25 - nd) to Q(29) */
			*a0im = tim << (FBITS_LPCOEFS - 25 + nd);
		}
	} 

	/* see 4.6.18.6.2 - if magnitude of a0 or a1 >= 4 then a0 = a1 = 0 
	 * i.e. a0re < 4, a0im < 4, a1re < 4, a1im < 4
	 * Q29*Q29 = Q26
	 */
	if (zFlag || MULSHIFT32(*a0re, *a0re) + MULSHIFT32(*a0im, *a0im) >= MAG_16 || MULSHIFT32(*a1re, *a1re) + MULSHIFT32(*a1im, *a1im) >= MAG_16) {
		*a0re = *a0im = 0;
		*a1re = *a1im = 0;
	}

	/* no need to clip - we never changed the XBuf data, just used it to calculate a0 and a1 */
	if (gb < 3) {
		nd = 3 - gb;
		for (n1 = (NUM_TIME_SLOTS*SAMPLES_PER_SLOT + 6 + 2); n1 != 0; n1--) {
			XBuf[0] <<= nd;	XBuf[1] <<= nd;
			XBuf += XBUF_STRIDE;
		}
	}
}

/* HF generation of one patched subband over n time slots: XBufHi[n] = XBufLo[n] + a0 * XBufLo[n-1] + a1 * XBufLo[n-2]
 * (complex, Q28 coefficients), rows 64 complex samples apart; returns the guard bit mask of the new samples */
static int PatchSlots(const int *XBufLo, int *XBufHi, int n, int a0re, int a0im, int a1re, int a1im)
{
	int x2re = XBufLo[-2*XBUF_STRIDE + 0], x2im = XBufLo[-2*XBUF_STRIDE + 1];
	int x1re = XBufLo[-XBUF_STRIDE + 0], x1im = XBufLo[-XBUF_STRIDE + 1];
	int gbMask = 0;

	for (; n > 0; n--) {
		/* a0re/im, a1re/im are Q28 with at least 1 GB,
		 *   so the summing for AACre/im is fine (1 GB in, plus 1 from MULSHIFT32)
		 */
		int ACCre = MULSHIFT32(x2re, a1re) - MULSHIFT32(x2im, a1im);
		int ACCim = MULSHIFT32(x2re, a1im) + MULSHIFT32(x2im, a1re);
		x2re = x1re;
		x2im = x1im;

		ACCre += MULSHIFT32(x1re, a0re) - MULSHIFT32(x1im, a0im);
		ACCim += MULSHIFT32(x1re, a0im) + MULSHIFT32(x1im, a0re);
		x1re = XBufLo[0];	/* RE{XBuf[n]} */
		x1im = XBufLo[1];	/* IM{XBuf[n]} */
		XBufLo += XBUF_STRIDE;

		/* lost 4 fbits when scaling by a0re/im, a1re/im (Q28) */
		CLIP_2N_SHIFT30(ACCre, 4);
		ACCre += x1re;
		CLIP_2N_SHIFT30(ACCim, 4);
		ACCim += x1im;

		XBufHi[0] = ACCre;
		XBufHi[1] = ACCim;
		XBufHi += XBUF_STRIDE;

		gbMask |= FASTABS(ACCre) | FASTABS(ACCim);
	}
	return gbMask;
}

#ifdef HELIX_AAC_SBR_LP
/* PatchSlots for low power SBR: real samples and coefficients (IM{XBuf} stays 0) */
static int PatchSlotsLP(const int *XBufLo, int *XBufHi, int n, int a0, int a1)
{
	int x2 = XBufLo[-2*XBUF_STRIDE], x1 = XBufLo[-XBUF_STRIDE];
	int gbMask = 0;

	for (; n > 0; n--) {
		int acc = MULSHIFT32(x2, a1) + MULSHIFT32(x1, a0);

		x2 = x1;
		x1 = XBufLo[0];
		XBufLo += XBUF_STRIDE;
		CLIP_2N_SHIFT30(acc, 4);
		acc += x1;
		XBufHi[0] = acc;
		XBufHi += XBUF_STRIDE;
		gbMask |= FASTABS(acc);
	}
	return gbMask;
}

/**************************************************************************************
 * Function:    CalcLPCoefsLP
 *
 * Description: low power SBR: real LPC coefficients of every source band of the patches (calculated once),
 *                and the degree of aliasing of these bands (3GPP TS 26.410 lppTransposer)
 *
 * Outputs:     a0, a1 per source band (Q29), psi->degreeAlias of the source bands (Q30)
 **************************************************************************************/
static void CalcLPCoefsLP(PSInfoSBR *psi, SBRFreq *sbrFreq, int *a0, int *a1, int gb)
{
	int p, lb, hb, k1, k1Below, k1Below2, deg, a0im, a1im;

	lb = 64;
	hb = 0;
	for (p = 0; p < sbrFreq->numPatches; p++) {
		lb = MIN(lb, sbrFreq->patchStartSubband[p]);
		hb = MAX(hb, sbrFreq->patchStartSubband[p] + sbrFreq->patchNumSubbands[p]);
	}
	for (p = 0; p < 64; p++)
		psi->degreeAlias[p] = 0;

	k1Below = k1Below2 = 0;
	for (p = lb; p < hb; p++) {
		CalcLPCoefs(psi->XBuf[0][p], &a0[p], &a0im, &a1[p], &a1im, &k1, gb);
		if (p > 1) {
			deg = (1 << 30) - (MULSHIFT32(k1Below, k1Below) << 2);	/* 1 - k1Below^2 */
			/* even bands alias with k1 < 0, odd bands with k1 > 0 */
			if ((p & 1) == 0 ? k1 < 0 : k1 > 0) {
				int below = ((p & 1) == 0 ? k1Below < 0 : k1Below > 0);
				int below2 = ((p & 1) == 0 ? k1Below2 > 0 : k1Below2 < 0);

				if (below) {
					psi->degreeAlias[p] = (1 << 30);
					if (below2)
						psi->degreeAlias[p - 1] = deg;
				} else if (below2) {
					psi->degreeAlias[p] = deg;
				}
			}
		}
		k1Below2 = k1Below;
		k1Below = k1;
	}
}
#endif

/* PatchSlots, or PatchSlotsLP for low power SBR (real samples and coefficients) */
static int PatchSlotsSBR(PSInfoSBR *psi, const int *XBufLo, int *XBufHi, int n, int a0re, int a0im, int a1re, int a1im)
{
#ifdef HELIX_AAC_SBR_LP
	if (psi->lowPower)
		return PatchSlotsLP(XBufLo, XBufHi, n, a0re, a1re);
#endif
	(void)psi;
	return PatchSlots(XBufLo, XBufHi, n, a0re, a0im, a1re, a1im);
}

/**************************************************************************************
 * Function:    GenerateHighFreq
 *
 * Description: generate high frequencies with SBR (4.6.18.6)
 *
 * Inputs:      initialized PSInfoSBR struct
 *              initialized SBRGrid struct for this channel
 *              initialized SBRFreq struct for this SCE/CPE block
 *              initialized SBRChan struct for this channel
 *              index of current channel (0 for SCE, 0 or 1 for CPE)
 *
 * Outputs:     new high frequency samples starting at frequency kStart
 *
 * Return:      none
 **************************************************************************************/
void GenerateHighFreq(PSInfoSBR *psi, SBRGrid *sbrGrid, SBRFreq *sbrFreq, SBRChan *sbrChan, int ch)
{
	int band, newBW, c, t, gb, gbMask;
	int currPatch, p, x, k, g, i, iStart, iEnd, bw, bwsq;
	int a0re, a0im, a1re, a1im;
	int *XBufLo, *XBufHi;
	(void) ch;

	/* calculate array of chirp factors */
	for (band = 0; band < sbrFreq->numNoiseFloorBands; band++) {
		c = sbrChan->chirpFact[band];	/* previous (bwArray') */
		newBW = newBWTab[sbrChan->invfMode[0][band]][sbrChan->invfMode[1][band]];

		/* weighted average of new and old (can't overflow - total gain = 1.0) */
		if (newBW < c)
			t = MULSHIFT32(newBW, 0x60000000) + MULSHIFT32(0x20000000, c);	/* new is smaller: 0.75*new + 0.25*old */
		else
			t = MULSHIFT32(newBW, 0x74000000) + MULSHIFT32(0x0c000000, c);	/* new is larger: 0.90625*new + 0.09375*old */
		t <<= 1;

		if (t < 0x02000000)	/* below 0.015625, clip to 0 */
			t = 0;
		if (t > 0x7f800000)	/* clip to 0.99609375 */  
			t = 0x7f800000;

		/* save curr as prev for next time */
		sbrChan->chirpFact[band] = t;
		sbrChan->invfMode[0][band] = sbrChan->invfMode[1][band];
	}

	iStart = sbrGrid->envTimeBorder[0] + HF_ADJ;
	iEnd =   sbrGrid->envTimeBorder[sbrGrid->numEnv] + HF_ADJ;

	/* generate new high freqs from low freqs, patches, and chirp factors */
	k = sbrFreq->kStart;
	g = 0;
	bw = sbrChan->chirpFact[g];
	bwsq = MULSHIFT32(bw, bw) << 1;
	
	gbMask = (sbrChan->gbMask[0] | sbrChan->gbMask[1]);	/* older 32 | newer 8 */
	gb = CLZ(gbMask) - 1;
#ifdef HELIX_AAC_SBR_LP
	int lpA0[64], lpA1[64];

	if (psi->lowPower)
		CalcLPCoefsLP(psi, sbrFreq, lpA0, lpA1, gb);
#endif

	for (currPatch = 0; currPatch < sbrFreq->numPatches; currPatch++) {
		for (x = 0; x < sbrFreq->patchNumSubbands[currPatch]; x++) {
			/* map k to corresponding noise floor band */
			if (k >= sbrFreq->freqNoise[g+1]) {
				g++;
				bw = sbrChan->chirpFact[g];		/* Q31 */
				bwsq = MULSHIFT32(bw, bw) << 1;	/* Q31 */
			}
		
			p = sbrFreq->patchStartSubband[currPatch] + x;	/* low QMF band */
			XBufHi = psi->XBuf[iStart][k];
#ifdef HELIX_AAC_SBR_LP
			if (psi->lowPower)
				psi->degreeAlias[k] = (x == 0 ? 0 : psi->degreeAlias[p]);
#endif
			if (bw) {
#ifdef HELIX_AAC_SBR_LP
				if (psi->lowPower) {
					a0re = lpA0[p];
					a1re = lpA1[p];
					a0im = a1im = 0;
				} else
#endif
				CalcLPCoefs(psi->XBuf[0][p], &a0re, &a0im, &a1re, &a1im, 0, gb);

				a0re = MULSHIFT32(bw, a0re);	/* Q31 * Q29 = Q28 */
				a0im = MULSHIFT32(bw, a0im);
				a1re = MULSHIFT32(bwsq, a1re);
				a1im = MULSHIFT32(bwsq, a1im);

				/* the guard bit masks of slots before and from 32 are kept apart */
				i = MIN(iEnd, 32);
				if (iStart < i)
					sbrChan->gbMask[0] |= PatchSlotsSBR(psi, psi->XBuf[iStart][p], XBufHi, i - iStart,
						a0re, a0im, a1re, a1im);
				i = MAX(iStart, 32);
				if (i < iEnd)
					sbrChan->gbMask[1] |= PatchSlotsSBR(psi, psi->XBuf[i][p], psi->XBuf[i][k], iEnd - i,
						a0re, a0im, a1re, a1im);
			} else {
				XBufLo = (int *)psi->XBuf[iStart][p];
				for (i = iStart; i < iEnd; i++) {
					XBufHi[0] = XBufLo[0];
					XBufHi[1] = XBufLo[1];
					XBufLo += XBUF_STRIDE;
					XBufHi += XBUF_STRIDE;
				}
			}
			k++;	/* high QMF band */
		}
	}
}



#ifdef AAC_DSP_SBR
/* normalizes covariance sums to 30 bits, returns the shift (value = out * 2^shift) */
static int DspNormalize(const int *sums, int count, int *out)
{
	unsigned int m = 0;
	int i, sh;

	for (i = 0; i < count; i++)
		m |= (unsigned int)FASTABS(sums[i]);
	/* bit length of the largest magnitude minus 30 */
	sh = m ? 2 - CLZ(m) : -30;
	for (i = 0; i < count; i++)
		out[i] = sh >= 0 ? sums[i] >> sh : sums[i] << -sh;
	return sh;
}

/* CalcLPCoefs (real part) from the DSP covariance sums p01 p11 p12 p22 p02 of 16-bit band samples */
static void DspLPCoefs(const int *cov, int *a0re, int *a1re, int *k1)
{
	int v1[4], v2[1], n1, n2, nd, d, dInv, tre, zFlag = 0;
	int p01re, p11re, p12re, p22re, p02re;

	n1 = DspNormalize(cov, 4, v1);
	n2 = DspNormalize(cov + 4, 1, v2);
	p01re = v1[0];
	p11re = v1[1];
	p12re = v1[2];
	p22re = v1[3];
	p02re = v2[0];
	if (n1 < n2) {
		nd = MIN(n2 - n1, 31);
		p01re >>= nd;
		p12re >>= nd;
		p11re >>= nd;
		p22re >>= nd;
	} else if (n1 > n2) {
		nd = MIN(n1 - n2, 31);
		p02re >>= nd;
	}

	d = MULSHIFT32(p12re, p12re);
	d = MULSHIFT32(d, RELAX_COEF) << 1;
	d = MULSHIFT32(p11re, p22re) - d;
	*a0re = *a1re = 0;
	if (d > 0) {
		nd = CLZ(d) - 1;
		d <<= nd;
		dInv = InvRNormalized(d);
		tre = MULSHIFT32(p01re, p12re) - MULSHIFT32(p02re, p11re);
		tre = MULSHIFT32(tre, dInv);
		if (nd > 28 || (FASTABS(tre) >> (28 - nd)) >= 4)
			zFlag = 1;
		else
			*a1re = tre << (FBITS_LPCOEFS - 28 + nd);
	}

	if (p11re <= 0)
		*k1 = 0;
	else if (FASTABS(p01re) >= p11re)
		*k1 = (p01re > 0 ? -(1 << 30) : (1 << 30));
	else
		*k1 = -MULSHIFT32(p01re, InvRNormalized(p11re << (CLZ(p11re) - 1))) << (CLZ(p11re) - 1 + 2);

	if (p11re) {
		nd = CLZ(p11re) - 1;
		p11re <<= nd;
		dInv = InvRNormalized(p11re);
		tre = (p01re >> 3) + MULSHIFT32(p12re, *a1re);
		tre = -MULSHIFT32(tre, dInv);
		if (nd > 25 || (FASTABS(tre) >> (25 - nd)) >= 4)
			zFlag = 1;
		else
			*a0re = tre << (FBITS_LPCOEFS - 25 + nd);
	}

	if (zFlag || MULSHIFT32(*a0re, *a0re) >= MAG_16 || MULSHIFT32(*a1re, *a1re) >= MAG_16)
		*a0re = *a1re = 0;
}

/**************************************************************************************
 * Function:    DspGenerateHighFreq
 *
 * Description: GenerateHighFreq of low power SBR when the DSP keeps XBuf: chirp factors, LPC coefficients and
 *                degree of aliasing from the covariance sums of the DSP, and the patch table of the DSP
 *
 * Inputs:      cov: p01 p11 p12 p22 p02 per low band (sums >> 4 of 16-bit samples)
 *
 * Outputs:     ptab per high band: source band, a0 and a1 (Q14, chirp applied), copy flag
 **************************************************************************************/
void DspGenerateHighFreq(PSInfoSBR *psi, SBRFreq *sbrFreq, SBRChan *sbrChan, const int *cov, short *ptab)
{
	int band, newBW, c, t, currPatch, p, x, k, g, bw, bwsq, lb, hb, k1, k1Below, k1Below2, deg;
	int *lpA0 = psi->dspLpA0, *lpA1 = psi->dspLpA1;

	for (band = 0; band < sbrFreq->numNoiseFloorBands; band++) {
		c = sbrChan->chirpFact[band];
		newBW = newBWTab[sbrChan->invfMode[0][band]][sbrChan->invfMode[1][band]];
		if (newBW < c)
			t = MULSHIFT32(newBW, 0x60000000) + MULSHIFT32(0x20000000, c);
		else
			t = MULSHIFT32(newBW, 0x74000000) + MULSHIFT32(0x0c000000, c);
		t <<= 1;
		if (t < 0x02000000)
			t = 0;
		if (t > 0x7f800000)
			t = 0x7f800000;
		sbrChan->chirpFact[band] = t;
		sbrChan->invfMode[0][band] = sbrChan->invfMode[1][band];
	}

	lb = 64;
	hb = 0;
	for (p = 0; p < sbrFreq->numPatches; p++) {
		lb = MIN(lb, sbrFreq->patchStartSubband[p]);
		hb = MAX(hb, sbrFreq->patchStartSubband[p] + sbrFreq->patchNumSubbands[p]);
	}
	for (p = 0; p < 64; p++)
		psi->degreeAlias[p] = 0;
	k1Below = k1Below2 = 0;
	for (p = lb; p < hb; p++) {
		DspLPCoefs(cov + 5 * p, &lpA0[p], &lpA1[p], &k1);
		if (p > 1) {
			deg = (1 << 30) - (MULSHIFT32(k1Below, k1Below) << 2);
			if ((p & 1) == 0 ? k1 < 0 : k1 > 0) {
				int below = ((p & 1) == 0 ? k1Below < 0 : k1Below > 0);
				int below2 = ((p & 1) == 0 ? k1Below2 > 0 : k1Below2 < 0);

				if (below) {
					psi->degreeAlias[p] = (1 << 30);
					if (below2)
						psi->degreeAlias[p - 1] = deg;
				} else if (below2) {
					psi->degreeAlias[p] = deg;
				}
			}
		}
		k1Below2 = k1Below;
		k1Below = k1;
	}

	k = sbrFreq->kStart;
	g = 0;
	bw = sbrChan->chirpFact[g];
	bwsq = MULSHIFT32(bw, bw) << 1;
	for (currPatch = 0; currPatch < sbrFreq->numPatches; currPatch++) {
		for (x = 0; x < sbrFreq->patchNumSubbands[currPatch]; x++) {
			short *e = ptab + 4 * (k - sbrFreq->kStart);

			if (k >= sbrFreq->freqNoise[g+1]) {
				g++;
				bw = sbrChan->chirpFact[g];
				bwsq = MULSHIFT32(bw, bw) << 1;
			}
			p = sbrFreq->patchStartSubband[currPatch] + x;
			psi->degreeAlias[k] = (x == 0 ? 0 : psi->degreeAlias[p]);
			e[0] = p;
			if (bw) {
				/* Q28 coefficients to Q14 */
				int a0 = (MULSHIFT32(bw, lpA0[p]) + (1 << 13)) >> 14;
				int a1 = (MULSHIFT32(bwsq, lpA1[p]) + (1 << 13)) >> 14;

				e[1] = (short)MAX(-32767, MIN(32767, a0));
				e[2] = (short)MAX(-32767, MIN(32767, a1));
				e[3] = 0;
			} else {
				e[1] = e[2] = 0;
				e[3] = 1;
			}
			k++;
		}
	}
}
#endif
