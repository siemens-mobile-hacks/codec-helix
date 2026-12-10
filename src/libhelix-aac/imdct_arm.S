/*
 * IMDCT kernels for ARMv5TE, the same arithmetic as the C versions:
 * PreMultiply and PostMultiply of DCT4 (dct4.c), the twiddle rotations around the FFT with MULSHIFT32 (high word of
 * smull), or with HELIX_AAC_16BIT_COEFS with the 16-bit coefficients of aactabs16.c and smulw, and WriteCorePCM16
 * (imdct.c), the rounding and saturation of 32-bit IMDCT output to 16-bit PCM.
 * The operand that a multiply overwrites is always its last one, as ARMv5 requires RdHi != Rm.
 */

#if defined(HELIX_AAC_ARM_ASM)

	.syntax unified
	.arm
	.text

	.equ NMDCT_SHORT, 128
	.equ NMDCT_LONG, 1024
	.equ POST_SKIP_SHORT, 15
	.equ POST_SKIP_LONG, 1
	.equ AAC_MAX_NSAMPS, 1024
	.equ FBITS_OUT_IMDCT, 3		/* asserted in imdct.c */

/* void PreMultiply(int tabidx, int *zbuf1) */
	.global raac_PreMultiply
	.type raac_PreMultiply, %function
	.align 2
raac_PreMultiply:
	stmfd	sp!, {r4-r11, lr}
	ldr		r2, =raac_cos4sin4tabOffset
	ldr		r2, [r2, r0, lsl #2]
#ifdef HELIX_AAC_16BIT_COEFS
	ldr		r3, =raac_cos4sin4tab16
	add		r2, r2, r2, lsl #1
	add		r2, r3, r2					/* csptr = cos4sin4tab16 + offset * 3 / 4 words */
#else
	ldr		r3, =raac_cos4sin4tab
	add		r2, r3, r2, lsl #2			/* csptr */
#endif
	cmp		r0, #0
	moveq	r0, #NMDCT_SHORT
	movne	r0, #NMDCT_LONG
	add		r3, r1, r0, lsl #2
	sub		r3, r3, #4					/* zbuf2 = zbuf1 + nmdct - 1 */
	mov		r0, r0, lsr #2
1:
#ifdef HELIX_AAC_16BIT_COEFS
	ldmia	r2!, {r4-r6}				/* cps2a | sin2a, cps2b | sin2b, cms2a | cms2b */
	ldmia	r1, {r8, r11}				/* ar1, ai2 */
	ldr		r10, [r3]					/* ai1 */
	ldr		r9, [r3, #-4]				/* ar2 */
	add		r12, r8, r10
	smulwt	r12, r12, r4				/* t */
	smulwb	r8, r8, r6
	smulwb	r10, r10, r4
	add		r8, r8, r12					/* z1 = cms2a ar1 + t */
	sub		r10, r10, r12				/* z2 = cps2a ai1 - t */
	stmia	r1!, {r8, r10}
	add		r12, r9, r11
	smulwt	r12, r12, r5				/* t */
	smulwt	r9, r9, r6
	smulwb	r11, r11, r5
	add		r9, r9, r12					/* z1 = cms2b ar2 + t */
	sub		r11, r11, r12				/* z2 = cps2b ai2 - t */
	stmda	r3!, {r9, r11}				/* zbuf2[-1] = z1, zbuf2[0] = z2 */
#else
	ldmia	r2!, {r4-r7}				/* cps2a, sin2a, cps2b, sin2b */
	ldmia	r1, {r8, r11}				/* ar1, ai2 */
	ldr		r10, [r3]					/* ai1 */
	ldr		r9, [r3, #-4]				/* ar2 */

	add		r12, r8, r10
	smull	lr, r12, r5, r12			/* t = MULSHIFT32(sin2a, ar1 + ai1) */
	smull	lr, r10, r4, r10
	sub		r4, r4, r5, lsl #1			/* cms2 = cps2a - 2 sin2a */
	smull	lr, r8, r4, r8
	sub		r10, r10, r12				/* z2 = MULSHIFT32(cps2a, ai1) - t */
	add		r8, r8, r12					/* z1 = MULSHIFT32(cms2, ar1) + t */
	stmia	r1!, {r8, r10}

	add		r12, r9, r11
	smull	lr, r12, r7, r12			/* t = MULSHIFT32(sin2b, ar2 + ai2) */
	smull	lr, r11, r6, r11
	sub		r6, r6, r7, lsl #1
	smull	lr, r9, r6, r9
	sub		r11, r11, r12				/* z2 = MULSHIFT32(cps2b, ai2) - t */
	add		r9, r9, r12					/* z1 = MULSHIFT32(cms2, ar2) + t */
	stmda	r3!, {r9, r11}				/* zbuf2[-1] = z1, zbuf2[0] = z2 */

#endif
	subs	r0, r0, #1
	bne		1b
	ldmfd	sp!, {r4-r11, pc}
	.ltorg
	.size raac_PreMultiply, . - raac_PreMultiply

/* void PostMultiply(int tabidx, int *fft1) */
	.global raac_PostMultiply
	.type raac_PostMultiply, %function
	.align 2
raac_PostMultiply:
	stmfd	sp!, {r4-r11, lr}
	cmp		r0, #0
	moveq	r11, #NMDCT_SHORT
	movne	r11, #NMDCT_LONG
	moveq	r3, #((POST_SKIP_SHORT + 1) * 4)
	movne	r3, #((POST_SKIP_LONG + 1) * 4)
	mov		r0, r1						/* fft1 */
	add		r1, r0, r11, lsl #2
	sub		r1, r1, #4					/* fft2 = fft1 + nmdct - 1 */
	mov		r11, r11, lsr #2
#ifdef HELIX_AAC_16BIT_COEFS
	ldr		r2, =raac_cos1sin1tab16
	ldmia	r2, {r4, r5}				/* cps2 | sin2, cms2 */
	add		r2, r2, r3
1:
	ldmia	r0, {r7, r8}				/* ar1, ai1 */
	ldmda	r1, {r9, r10}				/* ar2, ai2 */
	add		r12, r7, r8
	smulwt	r12, r12, r4				/* t */
	smulwb	r8, r8, r4
	smulwb	r7, r7, r5
	sub		r8, r12, r8					/* fft2[0] = t - cps2 ai1 */
	add		r7, r12, r7					/* fft1[0] = t + cms2 ar1 */
	ldmia	r2, {r4, r5}
	add		r2, r2, r3
	rsb		r10, r10, #0
	add		r12, r9, r10
	smulwt	r12, r12, r4				/* t */
	smulwb	r10, r10, r4
	smulwb	r9, r9, r5
	sub		r10, r12, r10				/* fft2[-1] = t + cps2 ai2 */
	add		r9, r12, r9					/* fft1[1] = t + cms2 ar2 */
	stmia	r0!, {r7, r9}
	str		r8, [r1], #-4
	str		r10, [r1], #-4
#else
	ldr		r2, =raac_cos1sin1tab
	ldmia	r2, {r4, r5}				/* cps2, sin2 */
	add		r2, r2, r3
	sub		r6, r4, r5, lsl #1			/* cms2 */
1:
	ldmia	r0, {r7, r8}				/* ar1, ai1 */
	ldmda	r1, {r9, r10}				/* ar2, ai2 */

	add		r12, r7, r8
	smull	lr, r12, r5, r12			/* t = MULSHIFT32(sin2, ar1 + ai1) */
	smull	lr, r8, r4, r8
	sub		r8, r12, r8					/* fft2[0] = t - MULSHIFT32(cps2, ai1) */
	smull	lr, r7, r6, r7
	add		r7, r12, r7					/* fft1[0] = t + MULSHIFT32(cms2, ar1) */

	ldmia	r2, {r4, r5}
	add		r2, r2, r3
	rsb		r10, r10, #0
	add		r12, r9, r10
	smull	lr, r12, r5, r12			/* t = MULSHIFT32(sin2, ar2 - ai2) */
	smull	lr, r10, r4, r10
	sub		r10, r12, r10				/* fft2[-1] = t - MULSHIFT32(cps2, -ai2) */
	sub		r6, r4, r5, lsl #1
	smull	lr, r9, r6, r9
	add		r9, r12, r9					/* fft1[1] = t + MULSHIFT32(cms2, ar2) */

	stmia	r0!, {r7, r9}
	str		r8, [r1], #-4
	str		r10, [r1], #-4
#endif
	subs	r11, r11, #1
	bne		1b
	ldmfd	sp!, {r4-r11, pc}
	.ltorg
	.size raac_PostMultiply, . - raac_PostMultiply

/* void WriteCorePCM16(const int *in, short *outbuf, int nChans): AAC_MAX_NSAMPS samples, every nChans-th short */
	.global raac_WriteCorePCM16
	.type raac_WriteCorePCM16, %function
	.align 2
raac_WriteCorePCM16:
	stmfd	sp!, {r4-r7, lr}
	mov		r2, r2, lsl #1				/* output stride in bytes */
	mov		lr, #0x7f00
	orr		lr, lr, #0xff
	mov		r7, #(AAC_MAX_NSAMPS / 4)
1:
	ldmia	r0!, {r3-r6}
	.irp x, r3, r4, r5, r6
	add		\x, \x, #(1 << (FBITS_OUT_IMDCT - 1))
	mov		r12, \x, asr #(FBITS_OUT_IMDCT + 15)
	teq		r12, \x, asr #31
	mov		\x, \x, asr #FBITS_OUT_IMDCT
	eorne	\x, lr, \x, asr #31			/* saturate to 0x7fff or 0x8000 by the sign */
	strh	\x, [r1], r2
	.endr
	subs	r7, r7, #1
	bne		1b
	ldmfd	sp!, {r4-r7, pc}
	.size raac_WriteCorePCM16, . - raac_WriteCorePCM16

#endif
