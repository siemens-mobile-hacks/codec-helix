/*
 * Convolutions of the SBR QMF banks for ARMv5TE: the 64-band synthesis (see QMFSynthesisConv in sbrqmf.c) for one
 * or two channels, and the 32-band analysis (QMFAnalysisConvReorder).
 * Coefficients are the 16-bit pairs of cTabS16 (sbrqmfs16.c): smulw/smlaw take one cycle on ARM926, smull/smlal three.
 * The delay buffer is mirrored (delay[1280 + i] == delay[i], kept by QMFSynthesis), so the ten taps of every
 * output sample are fixed offsets from two pointers and need no ring wrap-around checks.
 */

#if defined(HELIX_AAC_ARM_ASM)

	.syntax unified
	.arm
	.text

	.equ DELAY_LEN, 1280
	.equ FBITS_OUT_QMFS, 3		/* asserted in sbrqmf.c */

/* void QMFSynthesisConv(const unsigned int *cTab16, int *delay, int dIdx, short *outbuf, int nChans) */
	.global raac_QMFSynthesisConv
	.type raac_QMFSynthesisConv, %function
raac_QMFSynthesisConv:
	push	{r4-r11, lr}
	ldr		r12, [sp, #36]				/* nChans */
	mov		r12, r12, lsl #1			/* output stride in bytes */
	add		r1, r1, r2, lsl #9			/* delay + dIdx * 128 ints */
	add		r1, r1, #(DELAY_LEN * 4)	/* p0 = mirror + dOff0 */
	sub		r2, r1, #4					/* p1 = mirror + dOff0 - 1 */
	sub		r1, r1, #2048				/* p0 and p1 biased to the middle tap: offsets 2048 .. -2048 */
	sub		r2, r2, #2048
	mov		lr, #64

1:
	ldmia	r0!, {r4-r8}				/* ten 16-bit coefficients */
	ldr		r10, [r1, #2048]
	ldr		r11, [r2, #2048]
	smulwb	r9, r10, r4
	ldr		r10, [r1, #1024]
	smlawt	r9, r11, r4, r9
	ldr		r11, [r2, #1024]
	smlawb	r9, r10, r5, r9
	ldr		r10, [r1]
	smlawt	r9, r11, r5, r9
	ldr		r11, [r2]
	smlawb	r9, r10, r6, r9
	ldr		r10, [r1, #-1024]
	smlawt	r9, r11, r6, r9
	ldr		r11, [r2, #-1024]
	smlawb	r9, r10, r7, r9
	ldr		r10, [r1, #-2048]
	smlawt	r9, r11, r7, r9
	ldr		r11, [r2, #-2048]
	smlawb	r9, r10, r8, r9
	add		r1, r1, #4
	smlawt	r9, r11, r8, r9
	sub		r2, r2, #4

	add		r9, r9, #(1 << (FBITS_OUT_QMFS - 1))
	mov		r9, r9, asr #FBITS_OUT_QMFS
	mov		r11, r9, asr #15
	teq		r11, r9, asr #31
	movne	r11, #0x7F00
	orrne	r11, r11, #0xFF
	eorne	r9, r11, r9, asr #31
	strh	r9, [r3], r12

	subs	lr, lr, #1
	bne		1b
	pop		{r4-r11, pc}
	.size raac_QMFSynthesisConv, . - raac_QMFSynthesisConv

/*
 * void QMFSynthesisConvStereo(const unsigned int *cTab16, const int *slotL, const int *slotR, short *outbuf)
 *
 * QMFSynthesisConv of two channels in one pass over the coefficients: slotX = delayX + dIdxX * 128 (mirrored delay
 * buffers), output interleaved L, R.
 */
	.global raac_QMFSynthesisConvStereo
	.type raac_QMFSynthesisConvStereo, %function
raac_QMFSynthesisConvStereo:
	push	{r4-r11, lr}
	mov		r5, r3						/* outbuf */
	add		r3, r2, #(DELAY_LEN * 4)	/* p0R */
	sub		r4, r3, #4					/* p1R */
	add		r1, r1, #(DELAY_LEN * 4)	/* p0L */
	sub		r2, r1, #4					/* p1L */
	sub		r1, r1, #2048				/* all four pointers biased to the middle tap: offsets 2048 .. -2048 */
	sub		r2, r2, #2048
	sub		r3, r3, #2048
	sub		r4, r4, #2048
	mov		lr, #64

	/* tap k of both channels at offset 2048 - 1024 k; loads alternate between r9 and r12 to hide the load delay */
	.macro TAP2 tap, coef, half, first
	ldr		r9, [r1, #(2048 - 1024 * \tap)]
	ldr		r12, [r3, #(2048 - 1024 * \tap)]
	.if \first
	smulw\half	r10, r9, \coef
	smulw\half	r11, r12, \coef
	.else
	smlaw\half	r10, r9, \coef, r10
	smlaw\half	r11, r12, \coef, r11
	.endif
	.endm

	.macro TAP2B tap, coef, half
	ldr		r9, [r2, #(2048 - 1024 * \tap)]
	ldr		r12, [r4, #(2048 - 1024 * \tap)]
	smlaw\half	r10, r9, \coef, r10
	smlaw\half	r11, r12, \coef, r11
	.endm

	.macro OUT acc
	add		\acc, \acc, #(1 << (FBITS_OUT_QMFS - 1))
	mov		\acc, \acc, asr #FBITS_OUT_QMFS
	mov		r9, \acc, asr #15
	teq		r9, \acc, asr #31
	movne	r9, #0x7F00
	orrne	r9, r9, #0xFF
	eorne	\acc, r9, \acc, asr #31
	strh	\acc, [r5], #2
	.endm

1:
	ldmia	r0!, {r6-r8}				/* c0..c5 */
	TAP2	0, r6, b, 1
	TAP2B	0, r6, t
	TAP2	1, r7, b, 0
	TAP2B	1, r7, t
	TAP2	2, r8, b, 0
	TAP2B	2, r8, t
	ldmia	r0!, {r6, r7}				/* c6..c9 */
	TAP2	3, r6, b, 0
	TAP2B	3, r6, t
	TAP2	4, r7, b, 0
	TAP2B	4, r7, t

	add		r1, r1, #4
	sub		r2, r2, #4
	add		r3, r3, #4
	sub		r4, r4, #4

	OUT		r10
	OUT		r11

	subs	lr, lr, #1
	bne		1b
	pop		{r4-r11, pc}
	.size raac_QMFSynthesisConvStereo, . - raac_QMFSynthesisConvStereo

/*
 * void QMFAnalysisConvReorder(const unsigned int *cTabA16, const int *newest, int *tBuf)
 *
 * QMFAnalysisConv fused with the uBuf -> tBuf reordering of QMFAnalysis. newest: last sample of the newest block in the
 * contiguous analysis delay buffer, tap j of output k at newest[-32 j - k]. cTabA16 (sbrqmfa16.c) holds the signs.
 * Output k = 0 goes to tBuf[0] (even taps) and tBuf[63] (odd taps), k > 0 to tBuf[2k - 1] and tBuf[64 - 2k].
 */
	.global raac_QMFAnalysisConvReorder
	.type raac_QMFAnalysisConvReorder, %function
raac_QMFAnalysisConvReorder:
	push	{r4-r11, lr}

	.macro ATAPS
	ldmia	r0!, {r4-r8}
	ldr		r9, [r1]
	ldr		r12, [r1, #-128]
	smulwb	r10, r9, r4
	ldr		r9, [r1, #-256]
	smulwt	r11, r12, r4
	ldr		r12, [r1, #-384]
	smlawb	r10, r9, r5, r10
	ldr		r9, [r1, #-512]
	smlawt	r11, r12, r5, r11
	ldr		r12, [r1, #-640]
	smlawb	r10, r9, r6, r10
	ldr		r9, [r1, #-768]
	smlawt	r11, r12, r6, r11
	ldr		r12, [r1, #-896]
	smlawb	r10, r9, r7, r10
	ldr		r9, [r1, #-1024]
	smlawt	r11, r12, r7, r11
	ldr		r12, [r1, #-1152]
	smlawb	r10, r9, r8, r10
	sub		r1, r1, #4
	smlawt	r11, r12, r8, r11
	.endm

	ATAPS
	str		r10, [r2], #4				/* tBuf[0] */
	str		r11, [r2, #(63 * 4 - 4)]	/* tBuf[63] */
	add		r3, r2, #(61 * 4)			/* tBuf[62] */
	mov		lr, #31
1:
	ATAPS
	str		r10, [r2], #8
	str		r11, [r3], #-8
	subs	lr, lr, #1
	bne		1b
	pop		{r4-r11, pc}
	.size raac_QMFAnalysisConvReorder, . - raac_QMFAnalysisConvReorder

#endif
