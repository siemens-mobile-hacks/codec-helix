/*
 * Baseline parametric stereo decoder (ISO/IEC 14496-3 8.6.4), see ps.h.
 */

#include <stddef.h>
#include "ps.h"
#include "assembly.h"

#ifdef AAC_ENABLE_PS

#if defined(__GNUC__)
#define PS_ALWAYS_INLINE	__inline __attribute__((always_inline))
#else
#define PS_ALWAYS_INLINE	__inline
#endif

#define PS_HF_ADJ		2		/* SBR QMF buffer row of time slot 0 */
#define PS_SAMPLE_MAX	0x1FFFFFFF	/* keeps the 2 guard bits the synthesis QMF needs */

/* Table 8.48: parameter band of each hybrid subband */
static const unsigned char kToI20[PS_BANDS] = {
	 1,  0,  0,  1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 14, 15,
	15, 15, 16, 16, 16, 16, 17, 17, 17, 17, 17, 18, 18, 18, 18, 18, 18, 18, 18,
	18, 18, 18, 18, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19,
	19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19
};

static const unsigned char nrParTab[6] = { 10, 20, 34, 10, 20, 34 };
static const unsigned char numEnvTab[2][4] = { { 0, 1, 2, 4 }, { 1, 2, 3, 4 } };
static const unsigned char log2NumEnv[5] = { 0, 0, 1, 0, 2 };


/* complex multiply by a packed Q15 coefficient: c1 = { re | -im << 16 }, c2 = { im | re << 16 }; result halved */
#define CMUL_RE(xRe, xIm, c1)	SMLAWT((xIm), (c1), SMULWB((xRe), (c1)))
#define CMUL_IM(xRe, xIm, c2)	SMLAWT((xIm), (c2), SMULWB((xRe), (c2)))

static __inline int MulQ30(int x, int c)
{
	return MULSHIFT32(x, c) << 2;
}

static __inline int MulQ31(int x, int c)
{
	return MULSHIFT32(x, c) << 1;
}

/* x * 4 limited to the synthesis input range */
static __inline int ClipQuarter(int x)
{
	if (x > (PS_SAMPLE_MAX >> 2))
		return PS_SAMPLE_MAX;
	if (x < -(PS_SAMPLE_MAX >> 2))
		return -PS_SAMPLE_MAX;
	return x << 2;
}

static __inline int Clip(int x)
{
	if ((unsigned int)(x + PS_SAMPLE_MAX) > 2u * PS_SAMPLE_MAX)
		return x < 0 ? -PS_SAMPLE_MAX : PS_SAMPLE_MAX;
	return x;
}

/* l = h11 s + h21 d, r = h12 s + h22 d; h02 = { h11 | h21 << 16 }, h13 = { h12 | h22 << 16 } in Q14; s may be l.
 * The products are a quarter of the result: one test of all four decides whether any needs clipping. */
static PS_ALWAYS_INLINE void MixBand(unsigned int h02, unsigned int h13, const int *s, int dRe, int dIm, int *l, int *r)
{
	int sRe = s[0], sIm = s[1];
	int lRe = SMLAWT(dRe, h02, SMULWB(sRe, h02));
	int lIm = SMLAWT(dIm, h02, SMULWB(sIm, h02));
	int rRe = SMLAWT(dRe, h13, SMULWB(sRe, h13));
	int rIm = SMLAWT(dIm, h13, SMULWB(sIm, h13));

	if ((unsigned int)((lRe ^ (lRe >> 31)) | (lIm ^ (lIm >> 31)) | (rRe ^ (rRe >> 31)) | (rIm ^ (rIm >> 31))) >= (PS_SAMPLE_MAX >> 2)) {
		l[0] = ClipQuarter(lRe);
		l[1] = ClipQuarter(lIm);
		r[0] = ClipQuarter(rRe);
		r[1] = ClipQuarter(rIm);
		return;
	}
	l[0] = lRe << 2;
	l[1] = lIm << 2;
	r[0] = rRe << 2;
	r[1] = rIm << 2;
}

/* mixing matrix Q30 { h11, h12, h21, h22 } to the Q14 pairs of MixBand */
static __inline void PackMix(const int *h, unsigned int *h02, unsigned int *h13)
{
	*h02 = ((unsigned int)h[0] >> 16) | ((unsigned int)h[2] & 0xFFFF0000u);
	*h13 = ((unsigned int)h[1] >> 16) | ((unsigned int)h[3] & 0xFFFF0000u);
}

/* acc + |x / 2|^2 in 64 bits: the transient detector compares powers over a wide dynamic range; halving keeps the
 * sum of all 58 components of parameter band 19 below 2^62 even at full scale */
static __inline Word64 AddPower(Word64 acc, const int *x)
{
	int re = x[0] >> 1, im = x[1] >> 1;

	return MADD64(MADD64(acc, re, re), im, im);
}

/* x * c for a non-negative energy x and a Q31 factor 0 <= c < 1 */
static __inline Word64 MulEnergyQ31(Word64 x, int c)
{
	unsigned int hi = (unsigned int)(x >> 32), lo = (unsigned int)x;

	return (Word64)(((unsigned long long)hi * (unsigned int)c) << 1) + (Word64)(((unsigned long long)lo * (unsigned int)c) >> 31);
}

/* all-pass decorrelator (8.6.4.5.3) of count bands from band k: hist = sHistShort[k][(pos - 2) & 3] (s delayed by
 * 2 slots), coef = psAllpass[k], ap = apHist[k], wr = (pos & 7) * 8; d gets the output before the transient gain */
void PSDecorrelateBands(int (*d)[2], const int *hist, const unsigned int *coef, int (*ap)[PS_AP_HIST][2], int count, int wr);

#ifndef HELIX_AAC_ARM_ASM
/* one all-pass link with a delay of delay slots: c = { Q c1, Q c2, gain Q15 } */
#define ALLPASS_LINK(link, delay, c) do { \
	const int *old = (link)[(pos - (delay)) & (PS_AP_HIST - 1)]; \
	int newRe = (CMUL_RE(old[0], old[1], (c)[0]) - SMULWB(inRe, (c)[2])) << 1; \
	int newIm = (CMUL_IM(old[0], old[1], (c)[1]) - SMULWB(inIm, (c)[2])) << 1; \
	(link)[pos][0] = inRe + (SMULWB(newRe, (c)[2]) << 1); \
	(link)[pos][1] = inIm + (SMULWB(newIm, (c)[2]) << 1); \
	inRe = newRe; \
	inIm = newIm; \
} while (0)

void PSDecorrelateBands(int (*d)[2], const int *hist, const unsigned int *coef, int (*ap)[PS_AP_HIST][2], int count, int wr)
{
	int pos = wr >> 3;
	int i;

	for (i = 0; i < count; i++, hist += 2 * PS_HIST_SHORT, coef += 11, ap += 3) {
		int inRe = CMUL_RE(hist[0], hist[1], coef[0]) << 1;
		int inIm = CMUL_IM(hist[0], hist[1], coef[1]) << 1;

		ALLPASS_LINK(ap[0], 3, coef + 2);
		ALLPASS_LINK(ap[1], 4, coef + 5);
		ALLPASS_LINK(ap[2], 5, coef + 8);
		d[i][0] = inRe;
		d[i][1] = inIm;
	}
}
#endif

/* clear the decorrelator, transient detector and hybrid filter history; keep the bitstream state */
void ResetPSProcessing(PSInfoPS *ps)
{
	int b, i;
	unsigned char *c = (unsigned char *)ps->hPrev;
	unsigned char *end = (unsigned char *)(ps + 1);

	while (c < end)
		*c++ = 0;
	for (b = 0; b < PS_PAR_BANDS; b++) {
		for (i = 0; i < 4; i++)
			ps->hPrev[b][i] = psMixHA[7][0][i];
	}
	ps->resetPending = 0;
}

void InitPS(PSInfoPS *ps)
{
	int i;
	unsigned char *c = (unsigned char *)ps;

	for (i = 0; i < (int)sizeof(PSInfoPS); i++)
		*c++ = 0;
	ps->enable = 1;
	ResetPSProcessing(ps);
}

/**************************************************************************************
 * Bitstream (8.6.4.4, ps_data)
 **************************************************************************************/

static int HuffDecode(BitStreamInfo *bsi, const PSHuffCode *tab, int n, int *bits)
{
	unsigned int peek = GetBitsNoAdvance(bsi, 20) << 12;
	int i;

	for (i = 0; i < n; i++) {
		unsigned int mask = 0xFFFFFFFFu << (32 - tab[i].len);
		if ((peek & mask) == tab[i].code) {
			AdvanceBitstream(bsi, tab[i].len);
			*bits += tab[i].len;
			return tab[i].value;
		}
	}
	return 0;
}

static void ParsePar(BitStreamInfo *bsi, signed char (*par)[PS_MAX_PAR], int e, int ePrev, int num, int dt,
	const PSHuffCode *tab, int n, int *bits)
{
	int b, val = 0;

	for (b = 0; b < num; b++) {
		if (dt) {
			par[e][b] = par[ePrev][b] + HuffDecode(bsi, tab, n, bits);
		} else {
			val += HuffDecode(bsi, tab, n, bits);
			par[e][b] = val;
		}
	}
}

static int ParseParams(BitStreamInfo *bsi, PSInfoPS *ps, int *bits)
{
	int e, b, frameClass;

	if (GetBits(bsi, 1)) {
		*bits += 1;
		ps->enableIID = GetBits(bsi, 1);
		*bits += 1;
		if (ps->enableIID) {
			int mode = GetBits(bsi, 3);
			*bits += 3;
			if (mode > 5)
				return -1;
			ps->nrIIDPar = nrParTab[mode];
			ps->iidQuant = mode > 2;
		}
		ps->enableICC = GetBits(bsi, 1);
		*bits += 1;
		if (ps->enableICC) {
			int mode = GetBits(bsi, 3);
			*bits += 3;
			if (mode > 5)
				return -1;
			ps->nrICCPar = nrParTab[mode];
			ps->iccMode = mode;
		}
		ps->enableExt = GetBits(bsi, 1);
		*bits += 1;
		ps->start = 1;
	} else {
		*bits += 1;
	}

	frameClass = GetBits(bsi, 1);
	ps->numEnvOld = ps->numEnv;
	ps->numEnv = numEnvTab[frameClass][GetBits(bsi, 2)];
	*bits += 3;

	ps->borderPos[0] = -1;
	for (e = 1; e <= ps->numEnv; e++) {
		if (frameClass) {
			ps->borderPos[e] = GetBits(bsi, 5);
			*bits += 5;
			if (ps->borderPos[e] < ps->borderPos[e - 1])
				return -1;
		} else {
			ps->borderPos[e] = ((e * PS_SLOTS) >> log2NumEnv[ps->numEnv]) - 1;
		}
	}

	for (e = 0; e < ps->numEnv; e++) {
		int ePrev = e ? e - 1 : ps->numEnvOld - 1;
		if (ePrev < 0)
			ePrev = 0;

		if (ps->enableIID) {
			int dt = GetBits(bsi, 1);
			int limit = 7 + 8 * ps->iidQuant;
			*bits += 1;
			if (ps->iidQuant)
				ParsePar(bsi, ps->iidPar, e, ePrev, ps->nrIIDPar, dt, dt ? psHuff_iid_dt1 : psHuff_iid_df1, 61, bits);
			else
				ParsePar(bsi, ps->iidPar, e, ePrev, ps->nrIIDPar, dt, dt ? psHuff_iid_dt0 : psHuff_iid_df0, 29, bits);
			for (b = 0; b < ps->nrIIDPar; b++) {
				if (ps->iidPar[e][b] > limit || ps->iidPar[e][b] < -limit)
					return -1;
			}
		} else {
			for (b = 0; b < PS_MAX_PAR; b++)
				ps->iidPar[e][b] = 0;
		}
	}

	for (e = 0; e < ps->numEnv; e++) {
		int ePrev = e ? e - 1 : ps->numEnvOld - 1;
		if (ePrev < 0)
			ePrev = 0;

		if (ps->enableICC) {
			int dt = GetBits(bsi, 1);
			*bits += 1;
			ParsePar(bsi, ps->iccPar, e, ePrev, ps->nrICCPar, dt, dt ? psHuff_icc_dt : psHuff_icc_df, 15, bits);
			for (b = 0; b < ps->nrICCPar; b++) {
				if ((unsigned char)ps->iccPar[e][b] > 7)
					return -1;
			}
		} else {
			for (b = 0; b < PS_MAX_PAR; b++)
				ps->iccPar[e][b] = 0;
		}
	}

	/* extension data carries IPD/OPD, which baseline PS does not use */
	if (ps->enableExt) {
		int cnt = GetBits(bsi, 4);
		*bits += 4;
		if (cnt == 15) {
			cnt += GetBits(bsi, 8);
			*bits += 8;
		}
		for (cnt *= 8; cnt > 0; cnt -= 16) {
			int n = cnt < 16 ? cnt : 16;
			GetBits(bsi, n);
			*bits += n;
		}
	}

	/* the last envelope must end at the last time slot: repeat the last parameters if it does not */
	if (ps->numEnv == 0 || ps->borderPos[ps->numEnv] < PS_SLOTS - 1) {
		int src = ps->numEnv ? ps->numEnv - 1 : ps->numEnvOld - 1;
		if (src >= 0 && src != ps->numEnv) {
			for (b = 0; b < PS_MAX_PAR; b++) {
				ps->iidPar[ps->numEnv][b] = ps->iidPar[src][b];
				ps->iccPar[ps->numEnv][b] = ps->iccPar[src][b];
			}
		}
		ps->numEnv++;
		ps->borderPos[ps->numEnv] = PS_SLOTS - 1;
	}
	return 0;
}

/**************************************************************************************
 * Function:    ParsePSData
 *
 * Description: unpack ps_data() from an SBR extension
 *
 * Return:      number of bits consumed (all of bitsLeft on error)
 **************************************************************************************/
int ParsePSData(BitStreamInfo *bsi, PSInfoPS *ps, int bitsLeft)
{
	int bits = 0;

	ps->seen = 1;
	if (ParseParams(bsi, ps, &bits) == 0 && bits <= bitsLeft)
		return bits;

	ps->start = 0;
	ps->numEnv = 0;
	for (int rest = bitsLeft - bits; rest > 0; rest -= 16)
		GetBits(bsi, rest < 16 ? rest : 16);
	return bits > bitsLeft ? bits : bitsLeft;
}

/**************************************************************************************
 * Processing (8.6.4.5 - 8.6.4.6)
 **************************************************************************************/

static void MapTo20(signed char *out, const signed char *par, int num)
{
	int b;

	if (num == 34) {
		out[ 0] = (2*par[ 0] +   par[ 1]) / 3;
		out[ 1] = (  par[ 1] + 2*par[ 2]) / 3;
		out[ 2] = (2*par[ 3] +   par[ 4]) / 3;
		out[ 3] = (  par[ 4] + 2*par[ 5]) / 3;
		out[ 4] = (  par[ 6] +   par[ 7]) / 2;
		out[ 5] = (  par[ 8] +   par[ 9]) / 2;
		out[ 6] =    par[10];
		out[ 7] =    par[11];
		out[ 8] = (  par[12] +   par[13]) / 2;
		out[ 9] = (  par[14] +   par[15]) / 2;
		out[10] =    par[16];
		out[11] =    par[17];
		out[12] =    par[18];
		out[13] =    par[19];
		out[14] = (  par[20] +   par[21]) / 2;
		out[15] = (  par[22] +   par[23]) / 2;
		out[16] = (  par[24] +   par[25]) / 2;
		out[17] = (  par[26] +   par[27]) / 2;
		out[18] = (  par[28] +   par[29] +   par[30] +   par[31]) / 4;
		out[19] = (  par[32] +   par[33]) / 2;
	} else if (num == 10) {
		for (b = 0; b < 10; b++)
			out[2*b] = out[2*b + 1] = par[b];
	} else {
		for (b = 0; b < PS_PAR_BANDS; b++)
			out[b] = par[b];
	}
}

/* 8-band complex hybrid filter of QMF band 0, folded into 6 subbands (8.6.4.3).
 * Filter 7 - q is the conjugate of filter q, so with SR, SI = sum of re(f) * (in[j] + in[12 - j]) over re and im and
 * DR, DI = sum of im(f) * (in[j] - in[12 - j]): y[q] = (SR - DI, SI + DR), y[7 - q] = (SR + DI, SI - DR); the folded
 * outputs y[2] + y[5] and y[3] + y[4] are just 2 (SR, SI). */
void PSHybridAnalysis8(const int (*in)[2], int (*out)[2], const unsigned int (*filter)[7]);

#ifndef HELIX_AAC_ARM_ASM
void PSHybridAnalysis8(const int (*in)[2], int (*out)[2], const unsigned int (*filter)[7])
{
	int j, q;
	int sumRe[6], difIm[6], sumIm[6], difRe[6];
	int cRe = in[6][0] >> 1, cIm = in[6][1] >> 1;

	for (j = 0; j < 6; j++) {
		sumRe[j] = (in[j][0] + in[12 - j][0]) >> 1;
		difIm[j] = (in[j][1] - in[12 - j][1]) >> 1;
		sumIm[j] = (in[j][1] + in[12 - j][1]) >> 1;
		difRe[j] = (in[j][0] - in[12 - j][0]) >> 1;
	}
	for (q = 0; q < 4; q++) {
		const unsigned int *f = filter[q];
		int sr = SMULWB(cRe, f[6]);
		int si = SMULWB(cIm, f[6]);
		for (j = 0; j < 6; j++) {
			sr += SMULWB(sumRe[j], f[j]);
			si += SMULWB(sumIm[j], f[j]);
		}
		if (q < 2) {
			int dr = 0, di = 0;
			for (j = 0; j < 6; j++) {
				dr += SMULWT(difRe[j], f[j]);
				di += SMULWT(difIm[j], f[j]);
			}
			/* Q17 coefficients on halved inputs: full scale; q = 0, 1 go to subbands 2, 3 and their conjugates 7, 6 to 1, 0 */
			out[2 + q][0] = sr - di;		out[2 + q][1] = si + dr;
			out[1 - q][0] = sr + di;		out[1 - q][1] = si - dr;
		} else {
			out[2 + q][0] = sr << 1;		out[2 + q][1] = si << 1;
		}
	}
}
#endif

/* 2-band real hybrid filter of QMF bands 1 and 2 */
static void HybridAnalysis2(const int (*in)[2], int (*out)[2], int reverse)
{
	int c;

	for (c = 0; c < 2; c++) {
		int mid = MulQ31(in[6][c], psHybrid2[6]);
		long long op = (long long)psHybrid2[1] * (in[1][c] + in[11][c]) +
			(long long)psHybrid2[3] * (in[3][c] + in[9][c]) +
			(long long)psHybrid2[5] * (in[5][c] + in[7][c]);
		int side = (int)((op + 0x40000000) >> 31);
		out[reverse][c] = mid + side;
		out[!reverse][c] = mid - side;
	}
}

/* transient detection (8.6.4.5.2): gain per parameter band, Q15 */
void PSTransientGains(PSTransients *tr, const Word64 *power, int *gain, int decay);

#ifdef HELIX_AAC_ARM_ASM
_Static_assert(PS_PAR_BANDS == 20 && offsetof(PSTransients, powerSmooth) == 160 &&
	offsetof(PSTransients, peakDecayDiffSmooth) == 320, "ps_arm.S assumes these values");
#else
void PSTransientGains(PSTransients *tr, const Word64 *power, int *gain, int decay)
{
	int i;

	for (i = 0; i < PS_PAR_BANDS; i++) {
		Word64 p = power[i];
		Word64 peak = MulEnergyQ31(tr->peakDecayNrg[i], decay);
		Word64 smooth, diff;

		if (peak < p)
			peak = p;
		tr->peakDecayNrg[i] = peak;
		smooth = tr->powerSmooth[i] += (p - tr->powerSmooth[i] + 2) >> 2;
		diff = tr->peakDecayDiffSmooth[i] += (peak - p - tr->peakDecayDiffSmooth[i] + 2) >> 2;

		/* gain = min(1, smooth / (1.5 * diff)): diff scaled to 15 bits, so smooth < 1.5 * diff keeps smooth * 43691 in
		 * 32 bits */
		if (diff <= 0 || smooth >= diff + (diff >> 1)) {
			gain[i] = 0x7FFF;
		} else {
			unsigned int hi = (unsigned int)(diff >> 32);
			int sh = (hi ? 64 - CLZ(hi) : 32 - CLZ((unsigned int)diff)) - 15;
			if (sh > 0) {
				smooth >>= sh;
				diff >>= sh;
			}
			int g = diff ? (int)(((unsigned int)smooth * 43691u) / (unsigned int)diff) : 65535;
			if (g > 65535)
				g = 65535;
			gain[i] = g >> 1;
		}
	}
}
#endif

/**************************************************************************************
 * Function:    ApplyPSBegin, ApplyPSSlot, ApplyPSEnd
 *
 * Description: turn the mono SBR QMF signal into stereo, one time slot at a time so the caller can synthesise each
 *                slot while it is still in the cache
 *
 * Inputs:      XBuf rows PS_HF_ADJ + n hold QMF time slot n (n = 0..37: 32 slots and the
 *                lookahead of the hybrid filter in the low bands)
 *              qmfBands = number of active QMF bands (kx + M)
 *
 * Outputs:     ApplyPSSlot: left channel of slot n in place in XBuf, right channel in ps->RRow
 **************************************************************************************/
void ApplyPSBegin(PSInfoPS *ps, int (*XBuf)[XBUF_BANDS][2], int qmfBands)
{
	int kTop, e, n, b, k, i, q;

	kTop = qmfBands + 7;
	if (kTop > PS_BANDS)
		kTop = PS_BANDS;
	if (kTop < 10)
		kTop = 10;
	for (k = kTop; k < ps->kTopPrev; k++) {
		for (i = 0; i < PS_HIST_SHORT; i++)
			ps->sHistShort[k][i][0] = ps->sHistShort[k][i][1] = 0;
		if (k >= PS_ALLPASS_BANDS && k < PS_SHORT_DELAY_BAND) {
			for (i = 0; i < PS_HIST; i++)
				ps->sHistLong[k - PS_ALLPASS_BANDS][i][0] = ps->sHistLong[k - PS_ALLPASS_BANDS][i][1] = 0;
		}
		if (k < PS_ALLPASS_BANDS) {
			for (q = 0; q < 3; q++) {
				for (i = 0; i < PS_AP_HIST; i++)
					ps->apHist[k][q][i][0] = ps->apHist[k][q][i][1] = 0;
			}
		}
	}
	ps->kTopPrev = kTop;
	ps->kTop = kTop;

	for (e = 0; e < ps->numEnv; e++) {
		MapTo20(ps->iid20[e], ps->iidPar[e], ps->enableIID ? ps->nrIIDPar : 20);
		MapTo20(ps->icc20[e], ps->iccPar[e], ps->enableICC ? ps->nrICCPar : 20);
	}

	for (b = 0; b < 3; b++) {
		for (n = 0; n < PS_SLOTS + PS_HYBRID_LOOKAHEAD; n++) {
			ps->hybridIn[b][PS_HYBRID_LOOKAHEAD + n][0] = XBuf[PS_HF_ADJ + n][b][0];
			ps->hybridIn[b][PS_HYBRID_LOOKAHEAD + n][1] = XBuf[PS_HF_ADJ + n][b][1];
		}
	}
	ps->env = -1;
}

/* mixing matrix of envelope e: interpolated from the end of the previous one; quantised parameters often repeat, so
 * only the bands that change are stepped per slot */
static void StartEnvelope(PSInfoPS *ps, int e)
{
	const int (*mix)[8][4] = ps->iccMode < 3 ? psMixHA : psMixHB;
	int len = ps->borderPos[e + 1] - ps->borderPos[e];
	int recip = psRecip[len > 0 ? len : 1];
	int b, i;

	ps->nMoving = 0;
	for (b = 0; b < PS_PAR_BANDS; b++) {
		const int *hTo = mix[ps->iid20[e][b] + 7 + 23 * ps->iidQuant][ps->icc20[e][b]];
		const int *hFrom = e == 0 ? ps->hPrev[b] : mix[ps->iid20[e - 1][b] + 7 + 23 * ps->iidQuant][ps->icc20[e - 1][b]];
		int moving = 0;
		for (i = 0; i < 4; i++) {
			ps->h[b][i] = hFrom[i];
			ps->hStep[b][i] = MulQ30(hTo[i] - hFrom[i], recip);
			moving |= ps->hStep[b][i];
		}
		if (moving)
			ps->movingBands[ps->nMoving++] = b;
		else
			PackMix(ps->h[b], &ps->h02[b], &ps->h13[b]);
	}
}

/* mixing matrices h02, h13 of slot n */
static PS_ALWAYS_INLINE void StepMix(PSInfoPS *ps, int n)
{
	unsigned int *h02 = ps->h02, *h13 = ps->h13;
	int i;

	while (n > ps->borderPos[ps->env + 1])
		StartEnvelope(ps, ++ps->env);
	for (i = 0; i < ps->nMoving; i++) {
		int *h = ps->h[ps->movingBands[i]];
		const int *step = ps->hStep[ps->movingBands[i]];
		h[0] += step[0];
		h[1] += step[1];
		h[2] += step[2];
		h[3] += step[3];
		PackMix(h, &h02[ps->movingBands[i]], &h13[ps->movingBands[i]]);
	}
}

#ifdef HELIX_AAC_DSP
/* kToI20: end of the hybrid subbands of the parameter bands 8..19 */
static const unsigned char qmfParEnd[PS_PAR_BANDS - 8] = { 11, 12, 13, 14, 15, 16, 18, 21, 25, 30, 42, 71 };

/* OR of x ^ (x >> 31) over count pairs */
unsigned int PSCollectMagnitudes(const int (*x)[2], int count);
/* sum of AddPower over count > 0 pairs */
Word64 PSSumPower(const int (*x)[2], int count);

#ifndef HELIX_AAC_ARM_ASM
unsigned int PSCollectMagnitudes(const int (*x)[2], int count)
{
	unsigned int bits = 0;
	int k;

	for (k = 0; k < count; k++)
		bits |= (x[k][0] ^ (x[k][0] >> 31)) | (x[k][1] ^ (x[k][1] >> 31));
	return bits;
}

Word64 PSSumPower(const int (*x)[2], int count)
{
	Word64 sum = 0;
	int k;

	for (k = 0; k < count; k++)
		sum = AddPower(sum, x[k]);
	return sum;
}
#endif

/* bits of all magnitudes in the slots of the frame, qmfBands bands each, after ApplyPSBegin */
unsigned int FindPSPeak(const PSInfoPS *ps, int (*XBuf)[XBUF_BANDS][2], int qmfBands)
{
	unsigned int peak = 0;
	int n, k;

	for (n = 0; n < PS_SLOTS; n++)
		peak |= PSCollectMagnitudes((const int (*)[2])XBuf[PS_HF_ADJ + n], qmfBands);
	/* the hybrid filters reach 6 slots back and ahead */
	for (k = 0; k < 3; k++)
		peak |= PSCollectMagnitudes((const int (*)[2])ps->hybridIn[k],
			PS_HYBRID_LOOKAHEAD + PS_SLOTS + PS_HYBRID_LOOKAHEAD);
	return peak;
}

/* the part of ApplyPSSlot before the decorrelator: hybrid subbands s, transient gain and mixing matrices of slot n */
void AnalyzePSSlot(PSInfoPS *ps, int (*XBuf)[XBUF_BANDS][2], int n, int (*s)[2], int *gain)
{
	const int (*x)[2] = (const int (*)[2])XBuf[PS_HF_ADJ + n] + 3;
	Word64 power[PS_PAR_BANDS];
	int k = 10, b;

	StepMix(ps, n);
	PSHybridAnalysis8((const int (*)[2])ps->hybridIn[0][n], s, psHybrid8);
	HybridAnalysis2((const int (*)[2])ps->hybridIn[1][n], s + 6, 1);
	HybridAnalysis2((const int (*)[2])ps->hybridIn[2][n], s + 8, 0);

	/* parameter bands 0 and 1 have two hybrid subbands each, 2..7 one; from 8 on they are runs of QMF bands */
	power[0] = AddPower(AddPower(0, s[1]), s[2]);
	power[1] = AddPower(AddPower(0, s[0]), s[3]);
	for (b = 2; b < 8; b++)
		power[b] = AddPower(0, s[b + 2]);
	for (     ; b < PS_PAR_BANDS; b++) {
		int end = qmfParEnd[b - 8] < ps->kTop ? qmfParEnd[b - 8] : ps->kTop;
		int count = end - k;
		if (count <= 0) {
			power[b] = 0;
			continue;
		}
		power[b] = PSSumPower(x, count);
		x += count;
		k = end;
	}
	PSTransientGains(&ps->transients, power, gain, psPeakDecayFactor);
}
#endif

void ApplyPSSlot(PSInfoPS *ps, int (*XBuf)[XBUF_BANDS][2], int n)
{
	int s[10][2], gain[PS_PAR_BANDS];
	Word64 power[PS_PAR_BANDS], p19;
	int lHyb[10][2], rHyb[10][2], d[PS_ALLPASS_BANDS][2];
	int *xRow = XBuf[PS_HF_ADJ + n][0];
	int *rRow = ps->RRow[0];
	int kTop = ps->kTop;
	int kAllpass = kTop < PS_ALLPASS_BANDS ? kTop : PS_ALLPASS_BANDS;
	int kDelay14 = kTop < PS_SHORT_DELAY_BAND ? kTop : PS_SHORT_DELAY_BAND;
	int pos = ps->histPos, posShort = pos & (PS_HIST_SHORT - 1);
	unsigned int *h02 = ps->h02, *h13 = ps->h13;
	int k, i, q;

	StepMix(ps, n);

	/* hybrid subband signals of this slot; bands from 10 up are read in place from the QMF row */
	PSHybridAnalysis8((const int (*)[2])ps->hybridIn[0][n], s, psHybrid8);
	HybridAnalysis2((const int (*)[2])ps->hybridIn[1][n], s + 6, 1);
	HybridAnalysis2((const int (*)[2])ps->hybridIn[2][n], s + 8, 0);

	/* history for the decorrelator and power per parameter band for the transient detector */
	for (i = 0; i < PS_PAR_BANDS; i++)
		power[i] = 0;
	for (k = 0; k < 10; k++) {
		ps->sHistShort[k][posShort][0] = s[k][0];
		ps->sHistShort[k][posShort][1] = s[k][1];
		power[kToI20[k]] = AddPower(power[kToI20[k]], s[k]);
	}
	for (k = 10; k < kAllpass; k++) {
		const int *x = &xRow[2*(k - 7)];
		ps->sHistShort[k][posShort][0] = x[0];
		ps->sHistShort[k][posShort][1] = x[1];
		power[kToI20[k]] = AddPower(power[kToI20[k]], x);
	}
	for (k = kAllpass; k < kDelay14; k++) {
		const int *x = &xRow[2*(k - 7)];
		ps->sHistLong[k - PS_ALLPASS_BANDS][pos][0] = x[0];
		ps->sHistLong[k - PS_ALLPASS_BANDS][pos][1] = x[1];
		power[kToI20[k]] = AddPower(power[kToI20[k]], x);
	}
	for (k = kDelay14, p19 = 0; k < kTop; k++) {
		const int *x = &xRow[2*(k - 7)];
		ps->sHistShort[k][posShort][0] = x[0];
		ps->sHistShort[k][posShort][1] = x[1];
		p19 = AddPower(p19, x);
	}
	power[19] += p19;
	PSTransientGains(&ps->transients, power, gain, psPeakDecayFactor);

	/* all-pass decorrelator bands: the hybrid subbands, then QMF bands 3.. */
	PSDecorrelateBands(d, ps->sHistShort[0][(pos - 2) & (PS_HIST_SHORT - 1)], psAllpass[0], ps->apHist[0], kAllpass,
		(pos & (PS_AP_HIST - 1)) * 8);
	for (k = 0; k < 10; k++) {
		int b20 = kToI20[k], g = gain[b20];
		MixBand(h02[b20], h13[b20], s[k], SMULWB(d[k][0], g) << 1, SMULWB(d[k][1], g) << 1, lHyb[k], rHyb[k]);
	}
	for (k = 10; k < kAllpass; k++) {
		int b20 = kToI20[k], g = gain[b20];
		MixBand(h02[b20], h13[b20], &xRow[2*(k - 7)], SMULWB(d[k][0], g) << 1, SMULWB(d[k][1], g) << 1,
			&xRow[2*(k - 7)], &rRow[2*(k - 7)]);
	}

	/* plain delay bands: 14 slots up to band 41 */
	for (k = kAllpass; k < kDelay14; k++) {
		const int *x = ps->sHistLong[k - PS_ALLPASS_BANDS][(pos - 14) & (PS_HIST - 1)];
		int b20 = kToI20[k], g = gain[b20];
		MixBand(h02[b20], h13[b20], &xRow[2*(k - 7)], SMULWB(x[0], g) << 1, SMULWB(x[1], g) << 1,
			&xRow[2*(k - 7)], &rRow[2*(k - 7)]);
	}
	/* one slot above, all in parameter band 19 */
	if (kDelay14 < kTop) {
		unsigned int h02b = h02[19], h13b = h13[19];
		int g = gain[19], prev = (pos - 1) & (PS_HIST_SHORT - 1);
		for (k = kDelay14; k < kTop; k++) {
			const int *x = ps->sHistShort[k][prev];
			MixBand(h02b, h13b, &xRow[2*(k - 7)], SMULWB(x[0], g) << 1, SMULWB(x[1], g) << 1,
				&xRow[2*(k - 7)], &rRow[2*(k - 7)]);
		}
	}

	/* hybrid synthesis: sum the subbands back into QMF bands 0..2 */
	for (i = 0; i < 2; i++) {
		xRow[0 + i] = Clip(lHyb[0][i] + lHyb[1][i] + lHyb[2][i] + lHyb[3][i] + lHyb[4][i] + lHyb[5][i]);
		rRow[0 + i] = Clip(rHyb[0][i] + rHyb[1][i] + rHyb[2][i] + rHyb[3][i] + rHyb[4][i] + rHyb[5][i]);
		xRow[2 + i] = Clip(lHyb[6][i] + lHyb[7][i]);
		rRow[2 + i] = Clip(rHyb[6][i] + rHyb[7][i]);
		xRow[4 + i] = Clip(lHyb[8][i] + lHyb[9][i]);
		rRow[4 + i] = Clip(rHyb[8][i] + rHyb[9][i]);
	}
	for (q = kTop - 7; q < 64; q++)
		rRow[2*q + 0] = rRow[2*q + 1] = 0;

	ps->histPos = (pos + 1) & (PS_HIST - 1);
}

void ApplyPSEnd(PSInfoPS *ps)
{
	const int (*mix)[8][4] = ps->iccMode < 3 ? psMixHA : psMixHB;
	int b, i, n;

	for (b = 0; b < PS_PAR_BANDS; b++) {
		const int *hLast = mix[ps->iid20[ps->numEnv - 1][b] + 7 + 23 * ps->iidQuant][ps->icc20[ps->numEnv - 1][b]];
		for (i = 0; i < 4; i++)
			ps->hPrev[b][i] = hLast[i];
	}
	for (b = 0; b < 3; b++) {
		for (n = 0; n < PS_HYBRID_LOOKAHEAD; n++) {
			ps->hybridIn[b][n][0] = ps->hybridIn[b][PS_SLOTS + n][0];
			ps->hybridIn[b][n][1] = ps->hybridIn[b][PS_SLOTS + n][1];
		}
	}
}

#endif
