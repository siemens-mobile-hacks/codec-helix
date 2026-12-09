/*
 * Parametric stereo all-pass decorrelator for ARMv5TE (C version: PSDecorrelateBands in ps.c), several bands per call.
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

#endif
