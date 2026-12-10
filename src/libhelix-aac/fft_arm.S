/*
 * R4Core (fft.c) for ARMv5TE: the radix-4 passes of the AAC long and short block FFT, the same arithmetic as the
 * C version: the Q30 twiddles of twidTabOdd/twidTabEven with MULSHIFT32 (high word of smull), or with
 * HELIX_AAC_16BIT_COEFS the 16-bit pairs of twidTabOdd16/twidTabEven16 with smulw.
 * One butterfly works through c, d, b and then a, so all live values fit into registers.
 */

#if defined(HELIX_AAC_ARM_ASM)

	.syntax unified
	.arm
	.text

	.equ X, 0					/* stack: x */
	.equ BG, 4					/* groups left in this pass */
	.equ GP, 8					/* butterflies per group */
	.equ WTAB, 12				/* twiddles of this pass */
	.equ GROUP, 16				/* group counter */
	.equ WEND, 20				/* end of the twiddles of this pass */

/* MulTwiddle (fft.c): x = x * conj(w) for the twiddle words w0, w1 (both destroyed); t, lo scratch */
	.macro TWIDDLE xr, xi, w0, w1, t, lo
	add		\t, \xr, \xi
#ifdef HELIX_AAC_16BIT_COEFS
	smulwt	\t, \t, \w0				/* t = SMULWT(xr + xi, { ws | wi << 16 }) */
	smulwb	\xi, \xi, \w0
	add		\xi, \xi, \t					/* xi = SMULWB(xi, ws) + t */
	smulwb	\xr, \xr, \w1
	sub		\xr, \xr, \t					/* xr = SMULWB(xr, ws + 2 wi) - t */
#else
	smull	\lo, \t, \w1, \t			/* t = MULSHIFT32(wi, xr + xi) */
	smull	\lo, \xi, \w0, \xi
	add		\xi, \xi, \t					/* xi = MULSHIFT32(ws, xi) + t */
	add		\w0, \w0, \w1, lsl #1
	smull	\lo, \xr, \w0, \xr
	sub		\xr, \xr, \t					/* xr = MULSHIFT32(ws + 2 wi, xr) - t */
#endif
	.endm

/* void R4Core(int *x, int bg, int gp, const Twiddle *wtab) */
	.global raac_R4Core
	.type raac_R4Core, %function
	.align 2
raac_R4Core:
	push	{r4-r11, lr}
	sub		sp, sp, #24
	cmp		r1, #0
	beq		9f
	str		r0, [sp, #X]
	str		r1, [sp, #BG]
	str		r2, [sp, #GP]
	str		r3, [sp, #WTAB]

1:	/* one pass: step = 2 * gp ints, twiddles for gp butterflies */
	ldr		r2, [sp, #GP]
	ldr		r3, [sp, #WTAB]
	mov		r1, r2, lsl #3				/* step in bytes */
	add		r12, r2, r2, lsl #1
	add		r12, r3, r12, lsl #3		/* wtab + 6 * gp ints */
	str		r12, [sp, #WEND]
	ldr		r0, [sp, #X]
	ldr		r12, [sp, #BG]
	str		r12, [sp, #GROUP]

2:	/* one group */
	ldr		r2, [sp, #WTAB]

3:	/* one butterfly: a = r0, b = a + step, c = a + 2 step, d = a + 3 step */
	add		r3, r0, r1, lsl #1
	ldmia	r3, {r4, r5}				/* c */
	ldr		r6, [r2, #8]
	ldr		r7, [r2, #12]
	TWIDDLE	r4, r5, r6, r7, r8, r9

	add		r3, r3, r1
	ldmia	r3, {r6, r7}				/* d */
	ldr		r8, [r2, #16]
	ldr		r9, [r2, #20]
	TWIDDLE	r6, r7, r8, r9, r10, r11

	add		r8, r4, r6					/* cr + dr */
	sub		r9, r7, r5					/* di - ci */
	sub		r4, r4, r6					/* cr - dr */
	add		r5, r7, r5					/* di + ci */

	add		r12, r0, r1
	ldmia	r12, {r6, r7}				/* b */
	ldr		r11, [r2, #4]
	ldr		r10, [r2], #24
	TWIDDLE	r6, r7, r10, r11, r12, lr

	ldmia	r0, {r10, r11}				/* a */
	mov		r10, r10, asr #2
	mov		r11, r11, asr #2
	sub		r12, r10, r6				/* ar' = (ar >> 2) - br */
	add		r10, r10, r6				/* br' = (ar >> 2) + br */
	sub		lr, r11, r7					/* ai' */
	add		r11, r11, r7				/* bi' */

	add		r6, r12, r9
	add		r7, lr, r4
	stmia	r3, {r6, r7}				/* d = ar' + (di - ci), ai' + (cr - dr) */
	sub		r3, r3, r1
	sub		r6, r10, r8
	sub		r7, r11, r5
	stmia	r3, {r6, r7}				/* c = br' - (cr + dr), bi' - (di + ci) */
	sub		r3, r3, r1
	sub		r6, r12, r9
	sub		r7, lr, r4
	stmia	r3, {r6, r7}				/* b = ar' - (di - ci), ai' - (cr - dr) */
	add		r6, r10, r8
	add		r7, r11, r5
	stmia	r0!, {r6, r7}				/* a = br' + (cr + dr), bi' + (di + ci) */

	ldr		r12, [sp, #WEND]
	cmp		r2, r12
	bne		3b

	add		r0, r0, r1					/* next group: x += 4 step in total */
	add		r0, r0, r1, lsl #1
	ldr		r12, [sp, #GROUP]
	subs	r12, r12, #1
	str		r12, [sp, #GROUP]
	bne		2b

	ldr		r12, [sp, #WEND]			/* next pass: wtab += 6 gp, gp <<= 2, bg >>= 2 */
	str		r12, [sp, #WTAB]
	ldr		r12, [sp, #GP]
	mov		r12, r12, lsl #2
	str		r12, [sp, #GP]
	ldr		r12, [sp, #BG]
	movs	r12, r12, lsr #2
	str		r12, [sp, #BG]
	bne		1b

9:
	add		sp, sp, #24
	pop		{r4-r11, pc}
	.size raac_R4Core, . - raac_R4Core

#endif
