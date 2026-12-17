/*
 * Offload of AAC filter banks, dequantization and SBR to a DSP or another processor (HELIX_AAC_DSP).
 *
 * AACSetDsp() hands steps of the following frames to the caller:
 *   - dequantize(): a long-block channel element without TNS, pulse data or PNS; taken = the caller dequantizes the
 *     element and applies its stereo processing, and must then take transform() of its channels.
 *   - transform(): IMDCT, window and overlap of one channel; taken = the caller writes the 1024 PCM samples of the
 *     channel at pcm (stride outChans) itself, AACDecode() leaves them untouched.
 *   - sbr*(): low power SBR of a channel pair (HELIX_AAC_SBR_LP), see below.
 *   - qmf*(): synthesis QMF of high-quality SBR in a mono element, with the decorrelation and mixing of parametric
 *     stereo (HELIX_AAC_SBR_LP), see below.
 * An operation that is not taken leaves the step to Helix, with the same result as without AACSetDsp().
 * transform() is required, dequantize() may be NULL. sbrAnalysis() NULL leaves the SBR of channel pairs to the CPU,
 * qmfStart() NULL the synthesis QMF of mono elements; otherwise the other sbr*() or qmf*() are required, and
 * sbrIdle() and sbrWait() with either.
 *
 * SBR of a channel pair runs as a chain of jobs while Helix decodes the core of the next frame:
 *   1. sbrAnalysis(half 0): QMF analysis of the first 16 slots of one channel; 0 = the CPU does the SBR of the pair.
 *   2. sbrAnalysis(half 1): the other 16 slots, then 16-bit rows with one exponent per band and the covariances of
 *      the low bands; sbrPackResult() reads the covariances and exponents.
 *   3. sbrPatch(): high bands predicted from low bands, energies per envelope; sbrPatchResult() reads them.
 *   4. sbrGain(): gains, noise and sines; sbrSynthesis(): QMF synthesis of the 32 slots.
 *   5. sbrPcm(): the 2048 PCM samples of the channel; the second channel of the pair follows from step 1.
 * Helix starts a step when sbrIdle() returns 1: from AACDecode() between its own steps, and from AACDspStep(), which a
 * caller runs whenever the processor may have finished a job. AACDspFinish() waits with sbrWait() for every step.
 * Operations do not fail towards Helix: a caller that loses its processor reports idle and writes silence.
 *
 * The synthesis QMF of a mono element runs in the same steps: qmfStart(), qmfSynthesis() for each of the 32 time slots,
 * qmfFinish(), each when sbrIdle() returns 1 or after sbrWait(). As with a channel pair the PCM is complete only while
 * the next frame is decoded, or after AACDspFinish(). The caller keeps the delay lines of the filter bank and of the
 * decorrelator from frame to frame; when it declines a frame after others that it took, Helix goes on with its own
 * lines, which miss those frames.
 */
#ifndef _AACDSP_H
#define _AACDSP_H

#define AACDSP_MAX_BANDS		64
#define AACDSP_SBR_MAX_SINES	8		/* per envelope in the sines of sbrGain() */

/* scale factor band of a long block: coefficients [pos, pos + len), dequantizer gain sf - 100 */
typedef struct _AACDspBand {
	short pos;
	short len;
	short gain;
} AACDspBand;

/* mid/side (intensity = 0) or intensity stereo with the scale factor and sign of the right channel */
typedef struct _AACDspStereoBand {
	short pos;
	short len;
	short intensity;
	short sf;
	short negative;
} AACDspStereoBand;

typedef struct _AACDspElement {
	int nChans;
	int downmix;				/* stereo element into mono output: one transform() for both channels */
	const int *coef[2];			/* quantized values */
	int nBands[2];
	AACDspBand bands[2][AACDSP_MAX_BANDS];
	int nStereo;
	AACDspStereoBand stereo[AACDSP_MAX_BANDS];
} AACDspElement;

/* time slot for the synthesis QMF, complex subband values {re, im}. With parametric stereo hybrid holds the 10 hybrid
 * subbands s[k] of the QMF bands 0..2, the QMF bands from 3 on are s[10] and up. The caller decorrelates s to d
 * (ISO 14496-3 8.6.4.5, 20 parameter bands) and mixes in parameter band b:
 *   left  = (mixLeft[b] & 0xFFFF) s + (mixLeft[b] >> 16) gain[b] d
 *   right = (mixRight[b] & 0xFFFF) s + (mixRight[b] >> 16) gain[b] d
 * with signed Q14 factors and the Q15 gain of the transient detector, then adds up the hybrid subbands. */
typedef struct _AACDspSlot {
	const int *bands;
	int nBands;					/* the bands from nBands on are zero */
	const int (*hybrid)[2];		/* NULL = mono */
	const unsigned int *mixLeft;
	const unsigned int *mixRight;
	const int *gain;
} AACDspSlot;

typedef struct _AACDspOps {
	/* returns 1 if the caller takes the element */
	int (*dequantize)(void *context, const AACDspElement *element);
	/* returns 1 if the caller takes the channel; coef: the coefficients unless dequantize() took them */
	int (*transform)(void *context, int chOut, int outChans, int *coef, int winSequence, int winShape,
		int prevWinShape, short *pcm);

	/* SBR, ch counts the channels of the stream; samples have fBits fraction bits */
	int (*sbrIdle)(void *context);
	void (*sbrWait)(void *context);
	int (*sbrAnalysis)(void *context, int ch, const int *samples, int fBits, int lowBands, int half);
	/* covariances: p01 p11 p12 p22 p02 per low band; exponents of the 64 bands */
	void (*sbrPackResult)(void *context, int lowBands, int *covariances, signed char *exponents);
	/* patches: 4 words per high band {source band, a0, a1 (Q14, chirp applied), 1 = plain copy};
	 * borders: rows of the numEnv + 1 envelope borders */
	void (*sbrPatch)(void *context, int kStart, int highBands, int rowStart, int rowEnd, const short *patches,
		int numEnv, const short *borders);
	/* energies: one per envelope and high band */
	void (*sbrPatchResult)(void *context, int highBands, int numEnv, unsigned int *energies, signed char *exponents);
	/* gains: 4 words per envelope and high band {gain mantissa, shift, noise mantissa, shift}; sines per envelope:
	 * {count, (band - kStart + 1, value for even sine index, value for odd sine index) x AACDSP_SBR_MAX_SINES} */
	void (*sbrGain)(void *context, int kStart, int highBands, int rowStart, int rowEnd, int numEnv,
		const short *gains, const short *sines, const signed char *outExponents, int noiseIndex, int sineIndex);
	/* bandsBefore low bands up to row border, bandsFrom after it; exponent of the synthesis input */
	void (*sbrSynthesis)(void *context, int ch, int bandsBefore, int border, int bandsFrom, int exponent);
	/* mix: average with the samples already at pcm (mono output of the pair) */
	void (*sbrPcm)(void *context, int ch, short *pcm, int stride, int mix);

	/* returns 1 if the caller takes the frame; chans: 2 with parametric stereo, else 1; peak: no value of its slots is
	 * larger than the bits set here, only with 2 channels */
	int (*qmfStart)(void *context, int chans, unsigned int peak);
	/* the 64 samples of the slot go to pcm at stride, those of the right channel to pcm + 1 */
	void (*qmfSynthesis)(void *context, const AACDspSlot *slot, short *pcm, int stride);
	void (*qmfFinish)(void *context);
	/* between frames: the filter bank of channel ch (0 = left) starts empty, the decorrelator with the right one */
	void (*qmfReset)(void *context, int ch);
} AACDspOps;

#endif	/* _AACDSP_H */
