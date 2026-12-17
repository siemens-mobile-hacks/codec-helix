/*
 * Kernels of parametric stereo for ARMv5TE: the all-pass decorrelator of several bands, the hybrid filter, the
 * transient detector and the sums over QMF bands (C versions with the same names in ps.c).
 */

#if defined(HELIX_AAC_ARM_ASM) && defined(HELIX_FEATURE_AUDIO_CODEC_AAC_PS)

	.syntax unified
	.arm
	.text

	.equ HIST_STRIDE, 32			/* bytes per band in sHistShort[band][PS_HIST_SHORT][2] */
	.equ COEF_STRIDE, 44			/* psAllpass[band][11] */
	.equ AP_STRIDE, 192				/* apHist[band][3][PS_AP_HIST][2] */
	.equ AP_LINK, 64				/* one link: PS_AP_HIST * 2 ints */

/*
 * one all-pass link m: input (inRe, inIm) -> output (outRe, outIm), registers alternate between links so no moves are
 * needed. r2: coefficients { Q c1, Q c2, gain }, r3: band history; [sp + 4 m] read offset, [sp + 12 + 4 m] write offset
 */
	.macro LINK m, inRe, inIm, outRe, outIm
	ldmia	r2!, {r6-r8}				/* Q c1, Q c2, gain */
	ldr		r5, [sp, #(4 * \m)]
	add		r5, r3, r5
	ldr		r4, [r5]					/* link re */
	ldr		r5, [r5, #4]				/* link im */
	smulwb	\outRe, r4, r6
	smlawt	\outRe, r5, r6, \outRe		/* Q * link, halved */
	smulwb	\outIm, r4, r7
	smlawt	\outIm, r5, r7, \outIm
	smulwb	r4, \inRe, r8
	sub		\outRe, \outRe, r4
	mov		\outRe, \outRe, lsl #1		/* new = Q link - g in */
	smulwb	r4, \inIm, r8
	sub		\outIm, \outIm, r4
	mov		\outIm, \outIm, lsl #1
	smulwb	r4, \outRe, r8
	add		r4, \inRe, r4, lsl #1			/* in + g new */
	smulwb	r5, \outIm, r8
	add		r5, \inIm, r5, lsl #1
	ldr		r6, [sp, #(12 + 4 * \m)]
	add		r6, r3, r6
	stmia	r6, {r4, r5}
	.endm

/*
 * void PSDecorrelateBands(int (*d)[2], const int *hist, const unsigned int *coef, int (*ap)[3][8][2], int count, int wr)
 *
 * hist: s of the first band delayed by 2 slots (sHistShort[k][(pos - 2) & 3]), coef: psAllpass[k], ap: apHist[k],
 * wr: (pos & 7) * 8. d[i] = all-pass output of band k + i, before the transient gain.
 */
	.global raac_PSDecorrelateBands
	.type raac_PSDecorrelateBands, %function
raac_PSDecorrelateBands:
	push	{r4-r11, lr}
	ldr		lr, [sp, #36]				/* count */
	ldr		r4, [sp, #40]				/* wr */
	cmp		lr, #0
	ble		9f
	sub		sp, sp, #24					/* link read offsets [0..8], write offsets [12..20] */
	.irp m, 0, 1, 2
	sub		r5, r4, #((3 + \m) * 8)
	and		r5, r5, #(AP_LINK - 1)
	add		r5, r5, #(\m * AP_LINK)
	str		r5, [sp, #(4 * \m)]
	add		r5, r4, #(\m * AP_LINK)
	str		r5, [sp, #(12 + 4 * \m)]
	.endr

1:
	ldmia	r1, {r4, r5}				/* x */
	add		r1, r1, #HIST_STRIDE
	ldmia	r2!, {r6, r7}				/* phi c1, c2 */
	smulwb	r9, r4, r6
	smlawt	r9, r5, r6, r9
	smulwb	r10, r4, r7
	smlawt	r10, r5, r7, r10
	mov		r9, r9, lsl #1				/* in = phi x */
	mov		r10, r10, lsl #1

	LINK 0, r9, r10, r11, r12
	LINK 1, r11, r12, r9, r10
	LINK 2, r9, r10, r11, r12

	stmia	r0!, {r11, r12}
	add		r3, r3, #AP_STRIDE
	subs	lr, lr, #1
	bne		1b
	add		sp, sp, #24
9:
	pop		{r4-r11, pc}
	.size raac_PSDecorrelateBands, . - raac_PSDecorrelateBands

/*
 * void PSHybridAnalysis8(const int (*in)[2], int (*out)[2], const unsigned int (*filter)[7])
 *
 * On the stack for j = 0..5: { sum re, sum im, difference re, difference im } of in[j] and in[12 - j], halved.
 * r8, r9 = SR, SI; r10, r11 = DR, DI; r12, lr = in[6], halved
 */
	.macro FILTER_SUMS dif
	mov		r8, #0
	mov		r9, #0
	.if \dif
	mov		r10, #0
	mov		r11, #0
	.endif
	mov		r3, sp
	.rept	6
	ldr		r0, [r2], #4
	ldmia	r3!, {r4-r7}
	smlawb	r8, r4, r0, r8
	smlawb	r9, r5, r0, r9
	.if \dif
	smlawt	r10, r6, r0, r10
	smlawt	r11, r7, r0, r11
	.endif
	.endr
	ldr		r0, [r2], #4
	smlawb	r8, r12, r0, r8
	smlawb	r9, lr, r0, r9
	.endm

	.global raac_PSHybridAnalysis8
	.type raac_PSHybridAnalysis8, %function
raac_PSHybridAnalysis8:
	push	{r4-r11, lr}
	sub		sp, sp, #96
	mov		r3, sp
	add		r12, r0, #96				/* in[12] */
	.rept	6
	ldmia	r0!, {r4, r5}
	ldmia	r12, {r6, r7}
	sub		r12, r12, #8
	add		r8, r4, r6
	add		r9, r5, r7
	sub		r10, r4, r6
	sub		r11, r5, r7
	mov		r8, r8, asr #1
	mov		r9, r9, asr #1
	mov		r10, r10, asr #1
	mov		r11, r11, asr #1
	stmia	r3!, {r8-r11}
	.endr
	ldmia	r0, {r12, lr}
	mov		r12, r12, asr #1
	mov		lr, lr, asr #1

	FILTER_SUMS 1
	sub		r4, r8, r11					/* out[2] = SR - DI, SI + DR */
	add		r5, r9, r10
	add		r6, r8, r11					/* out[1] = SR + DI, SI - DR */
	sub		r7, r9, r10
	str		r4, [r1, #16]
	str		r5, [r1, #20]
	str		r6, [r1, #8]
	str		r7, [r1, #12]
	FILTER_SUMS 1
	sub		r4, r8, r11					/* out[3] and out[0] */
	add		r5, r9, r10
	add		r6, r8, r11
	sub		r7, r9, r10
	str		r4, [r1, #24]
	str		r5, [r1, #28]
	stmia	r1, {r6, r7}
	FILTER_SUMS 0
	mov		r10, r8, lsl #1				/* out[4] = 2 SR, 2 SI */
	mov		r11, r9, lsl #1
	FILTER_SUMS 0
	mov		r8, r8, lsl #1				/* out[5] */
	mov		r9, r9, lsl #1
	str		r10, [r1, #32]
	str		r11, [r1, #36]
	str		r8, [r1, #40]
	str		r9, [r1, #44]
	add		sp, sp, #96
	pop		{r4-r11, pc}
	.size raac_PSHybridAnalysis8, . - raac_PSHybridAnalysis8

/*
 * void PSTransientGains(PSTransients *tr, const Word64 *power, int *gain, int decay)
 *
 * r5, r6 = power; r10, r12 = peak, then peak - power; r7, r8 = smoothed power; then r5, r6 = smoothed difference
 */
	.equ SMOOTH, 160				/* powerSmooth and peakDecayDiffSmooth behind peakDecayNrg */
	.equ DIF_SMOOTH, 320

	/* (lo, hi) += (xLo, xHi) - (lo, hi), a quarter of it rounded */
	.macro FOLLOW lo, hi, xLo, xHi
	subs	\xLo, \xLo, \lo
	sbc		\xHi, \xHi, \hi
	adds	\xLo, \xLo, #2
	adc		\xHi, \xHi, #0
	mov		\xLo, \xLo, lsr #2
	orr		\xLo, \xLo, \xHi, lsl #30
	adds	\lo, \lo, \xLo
	adc		\hi, \hi, \xHi, asr #2
	.endm

	.global raac_PSTransientGains
	.type raac_PSTransientGains, %function
raac_PSTransientGains:
	push	{r4-r11, lr}
	mov		r4, r3
	mov		r3, #20
1:
	ldmia	r0, {r7, r8}
	ldmia	r1!, {r5, r6}
	umull	r9, r10, r7, r4				/* peak * decay >> 31 */
	umull	r11, r12, r8, r4
	adds	r10, r10, r11
	adc		r12, r12, #0
	adds	r9, r9, r9
	adcs	r10, r10, r10
	adc		r12, r12, r12
	cmp		r10, r5
	sbcs	lr, r12, r6
	movlt	r10, r5
	movlt	r12, r6
	ldr		r7, [r0, #SMOOTH]
	ldr		r8, [r0, #(SMOOTH + 4)]
	stmia	r0, {r10, r12}
	subs	r10, r10, r5
	sbc		r12, r12, r6
	FOLLOW	r7, r8, r5, r6
	ldr		r5, [r0, #DIF_SMOOTH]
	ldr		r6, [r0, #(DIF_SMOOTH + 4)]
	str		r7, [r0, #SMOOTH]
	str		r8, [r0, #(SMOOTH + 4)]
	FOLLOW	r5, r6, r10, r12
	str		r5, [r0, #DIF_SMOOTH]
	str		r6, [r0, #(DIF_SMOOTH + 4)]
	add		r0, r0, #8

	/* gain 1 for a difference <= 0 or power >= 1.5 * difference */
	cmp		r5, #1
	sbcs	lr, r6, #0
	blt		2f
	mov		r9, r5, lsr #1
	orr		r9, r9, r6, lsl #31
	adds	r9, r9, r5
	adc		r11, r6, r6, asr #1
	cmp		r7, r9
	sbcs	lr, r8, r11
	blt		3f
2:
	mov		r9, #0x8000
	sub		r9, r9, #1
	str		r9, [r2], #4
	subs	r3, r3, #1
	bne		1b
	pop		{r4-r11, pc}

	/* both scaled to a difference of 15 bits; shifts by a register take 32..255 as 0 */
3:
	cmp		r6, #0
	clzne	r9, r6
	rsbne	r9, r9, #49
	clzeq	r9, r5
	rsbeq	r9, r9, #17
	cmp		r9, #0
	ble		4f
	rsb		r10, r9, #32
	sub		r11, r9, #32
	mov		r5, r5, lsr r9
	orr		r5, r5, r6, lsl r10
	orr		r5, r5, r6, lsr r11
	mov		r7, r7, lsr r9
	orr		r7, r7, r8, lsl r10
	orr		r7, r7, r8, lsr r11

	/* power * 43691 / difference: the quotient has at most 17 bits */
4:
	add		r9, r7, r7, lsl #2
	add		r9, r9, r9, lsl #4
	add		r9, r9, r9, lsl #8
	add		r7, r7, r9, lsl #1
	mov		r9, #0
	.irp	bit, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1
	cmp		r7, r5, lsl #\bit
	subhs	r7, r7, r5, lsl #\bit
	adc		r9, r9, r9
	.endr
	tst		r9, #0x8000					/* half the quotient, limited to 0x7FFF */
	bne		2b
	str		r9, [r2], #4
	subs	r3, r3, #1
	bne		1b
	pop		{r4-r11, pc}
	.size raac_PSTransientGains, . - raac_PSTransientGains

#ifdef HELIX_AAC_DSP
/* unsigned int PSCollectMagnitudes(const int (*x)[2], int count): OR of x ^ (x >> 31) */
	.global raac_PSCollectMagnitudes
	.type raac_PSCollectMagnitudes, %function
raac_PSCollectMagnitudes:
	push	{r4-r9}
	mov		r12, #0
	subs	r1, r1, #4
	blt		2f
1:
	ldmia	r0!, {r2-r9}
	.irp	reg, r2, r3, r4, r5, r6, r7, r8, r9
	eor		\reg, \reg, \reg, asr #31
	orr		r12, r12, \reg
	.endr
	subs	r1, r1, #4
	bge		1b
2:
	adds	r1, r1, #4
	beq		4f
3:
	ldmia	r0!, {r2, r3}
	eor		r2, r2, r2, asr #31
	orr		r12, r12, r2
	eor		r3, r3, r3, asr #31
	orr		r12, r12, r3
	subs	r1, r1, #1
	bne		3b
4:
	mov		r0, r12
	pop		{r4-r9}
	bx		lr
	.size raac_PSCollectMagnitudes, . - raac_PSCollectMagnitudes

/* Word64 PSSumPower(const int (*x)[2], int count): sum of (x >> 1)^2, count > 0 */
	.global raac_PSSumPower
	.type raac_PSSumPower, %function
raac_PSSumPower:
	push	{r4-r7}
	mov		r2, r0
	mov		r3, r1
	mov		r0, #0
	mov		r1, #0
	tst		r3, #1
	beq		1f
	ldmia	r2!, {r4, r5}
	mov		r4, r4, asr #1
	mov		r5, r5, asr #1
	smlal	r0, r1, r4, r4
	smlal	r0, r1, r5, r5
1:
	subs	r3, r3, #2
	blt		2f
	ldmia	r2!, {r4-r7}
	mov		r4, r4, asr #1
	mov		r5, r5, asr #1
	mov		r6, r6, asr #1
	mov		r7, r7, asr #1
	smlal	r0, r1, r4, r4
	smlal	r0, r1, r5, r5
	smlal	r0, r1, r6, r6
	smlal	r0, r1, r7, r7
	b		1b
2:
	pop		{r4-r7}
	bx		lr
	.size raac_PSSumPower, . - raac_PSSumPower
#endif

#endif
