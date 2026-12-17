/*
 * Offload of the MP3 synthesis to a DSP or another processor (HELIX_MP3_DSP).
 *
 * MP3SetDsp() hands two steps of every granule to the caller:
 *   - dequantize(): the quantized values of all channels, as segments of DequantChannel(); taken = the caller
 *     dequantizes, applies mid/side stereo and synthesizes the granule; not taken = Helix dequantizes it itself.
 *   - synthesize(): the dequantized coefficients of one channel; the caller runs alias reduction, IMDCT, overlap and
 *     the polyphase filter.
 * Either way MP3Decode() writes no PCM for the granule: the caller produces it. Granules with intensity stereo are
 * always dequantized by Helix. synthesize() is required, dequantize() may be NULL.
 */
#ifndef _MP3DSP_H
#define _MP3DSP_H

#define MP3DSP_MAX_SEGMENTS	48

/* one step of DequantChannel(): len quantized values, quantizer gain (gainI of DequantBlock), first output index and
 * output stride (1 for long blocks, 3 for the reordered short blocks) */
typedef struct _MP3DspSegment {
	short len;
	short gain;
	short out;
	short stride;
} MP3DspSegment;

typedef struct _MP3DspChannel {
	const int *huff;		/* quantized values, sign in bit 31 and magnitude */
	int nSegs;
	int blockType;
	int mixedBlock;
	MP3DspSegment segs[MP3DSP_MAX_SEGMENTS];
} MP3DspChannel;

typedef struct _MP3DspOps {
	/* returns 1 if the caller takes the granule, 0 to let Helix dequantize it; midSide: mid/side stereo is on */
	int (*dequantize)(void *context, const MP3DspChannel *channels, int nChans, int outChans, int midSide);
	/* coefficients of channel ch, nonZero of them are not zero */
	void (*synthesize)(void *context, int ch, int nChans, int outChans, int *coef, int nonZero, int blockType,
		int mixedBlock);
} MP3DspOps;

#endif	/* _MP3DSP_H */
