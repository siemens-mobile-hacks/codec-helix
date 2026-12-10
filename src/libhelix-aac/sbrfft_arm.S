/*
 * FFT32C (sbrfft.c) for ARMv5TE: bit reversal, the radix-8 first pass and the radix-4 pass of the 32-point SBR FFT
 * with the 16-bit twiddles of twidTabOdd32_16, the same arithmetic as the C version under HELIX_AAC_ARMV5E.
 * The radix-8 pass keeps all its values in registers, with sqrt(1/2) in r1 until the multiplies are done.
 */

#if defined(HELIX_AAC_ARM_ASM)

	.syntax unified
	.arm
	.text

	.equ SQRT1_2_HI, 0x5a00
	.equ SQRT1_2_LO, 0x82

/* swap the complex samples at word offsets a and b of r0 */
	.macro SWAPCPLX a, b
	ldr		r2, [r0, #(\a * 4)]
	ldr		r3, [r0, #(\a * 4 + 4)]
	ldr		r4, [r0, #(\b * 4)]
	ldr		r5, [r0, #(\b * 4 + 4)]
	str		r4, [r0, #(\a * 4)]
	str		r5, [r0, #(\a * 4 + 4)]
	str		r2, [r0, #(\b * 4)]
	str		r3, [r0, #(\b * 4 + 4)]
	.endm

/* x = x * conj(w) for the twiddle words w0 = { ws | wi << 16 }, w1 = ws + 2 wi; t scratch */
	.macro TWIDDLE xr, xi, w0, w1, t
	add		\t, \xr, \xi
	smulwt	\t, \t, \w0
	smulwb	\xi, \xi, \w0
	add		\xi, \xi, \t
	smulwb	\xr, \xr, \w1
	sub		\xr, \xr, \t
	.endm

/* void FFT32C(int *x) */
	.global raac_FFT32C
	.type raac_FFT32C, %function
	.align 2
raac_FFT32C:
	stmfd	sp!, {r4-r11, lr}

	SWAPCPLX 2, 32
	SWAPCPLX 4, 16
	SWAPCPLX 6, 48
	SWAPCPLX 10, 40
	SWAPCPLX 12, 24
	SWAPCPLX 14, 56
	SWAPCPLX 18, 36
	SWAPCPLX 22, 52
	SWAPCPLX 26, 44
	SWAPCPLX 30, 60
	SWAPCPLX 38, 50
	SWAPCPLX 46, 58

	/* radix-8 pass over 4 groups of 8 complex samples; r1 = sqrt(1/2) in Q15, then scratch */
	add		r1, r0, #256
	str		r1, [sp, #-4]!
1:
	mov		r1, #SQRT1_2_HI
	orr		r1, r1, #SQRT1_2_LO
	ldr		r2, [r0, #32]
	ldr		r3, [r0, #36]
	ldr		r4, [r0, #40]
	ldr		r5, [r0, #44]
	ldr		r6, [r0, #48]
	ldr		r7, [r0, #52]
	ldr		r8, [r0, #56]
	ldr		r9, [r0, #60]

	add		r10, r2, r4
	add		r11, r3, r5
	add		r12, r6, r8
	add		lr, r7, r9
	sub		r2, r2, r4
	sub		r3, r3, r5
	sub		r6, r6, r8
	sub		r7, r7, r9

	sub		r4, r2, r7
	add		r5, r2, r7
	sub		r8, r3, r6
	add		r9, r3, r6
	sub		r2, r4, r9
	add		r3, r4, r9
	sub		r6, r5, r8
	add		r7, r5, r8

	smulwb	r2, r2, r1
	smulwb	r3, r3, r1
	smulwb	r6, r6, r1
	smulwb	r7, r7, r1

	add		r4, r10, r12
	sub		r5, r10, r12
	add		r8, r11, lr
	sub		r9, r11, lr

	ldr		r10, [r0, #0]
	ldr		r11, [r0, #8]
	ldr		r12, [r0, #16]
	ldr		lr, [r0, #24]
	add		r10, r10, r11
	add		r12, r12, lr

	mov		r4, r4, asr #1
	add		r10, r10, r12
	add		r1, r4, r10, asr #1
	str		r1, [r0, #0]
	rsb		r1, r4, r10, asr #1
	str		r1, [r0, #32]

	mov		r9, r9, asr #1
	sub		r10, r10, r12, lsl #1
	add		r1, r9, r10, asr #1
	str		r1, [r0, #16]
	rsb		r1, r9, r10, asr #1
	str		r1, [r0, #48]
	add		r10, r10, r12

	sub		r10, r10, r11, lsl #1
	sub		r12, r12, lr, lsl #1

	ldr		r4, [r0, #4]
	ldr		r9, [r0, #12]
	ldr		r11, [r0, #20]
	ldr		lr, [r0, #28]
	add		r4, r4, r9
	add		r11, r11, lr

	mov		r8, r8, asr #1
	add		r4, r4, r11
	add		r1, r8, r4, asr #1
	str		r1, [r0, #4]
	rsb		r1, r8, r4, asr #1
	str		r1, [r0, #36]

	mov		r5, r5, asr #1
	sub		r4, r4, r11, lsl #1
	rsb		r1, r5, r4, asr #1
	str		r1, [r0, #20]
	add		r1, r5, r4, asr #1
	str		r1, [r0, #52]
	add		r4, r4, r11

	sub		r4, r4, r9, lsl #1
	sub		r11, r11, lr, lsl #1

	sub		r9, r10, r11
	add		r10, r10, r11
	add		lr, r4, r12
	sub		r4, r4, r12

	add		r1, r7, r10, asr #1
	str		r1, [r0, #8]
	rsb		r1, r6, r4, asr #1
	str		r1, [r0, #12]
	rsb		r1, r2, r9, asr #1
	str		r1, [r0, #24]
	rsb		r1, r3, lr, asr #1
	str		r1, [r0, #28]
	rsb		r1, r7, r10, asr #1
	str		r1, [r0, #40]
	add		r1, r6, r4, asr #1
	str		r1, [r0, #44]
	add		r1, r2, r9, asr #1
	str		r1, [r0, #56]
	add		r1, r3, lr, asr #1
	str		r1, [r0, #60]

	add		r0, r0, #64
	ldr		r1, [sp]
	cmp		r0, r1
	bne		1b
	add		sp, sp, #4

	/* radix-4 pass: 8 butterflies of the quarters x[0], x[16], x[32], x[48] (complex) */
	sub		r0, r0, #256
	ldr		r1, =raac_twidTabOdd32_16
	mov		r10, #8
2:
	ldmia	r1!, {r2, r3}
	ldr		r4, [r0, #64]
	ldr		r5, [r0, #68]
	TWIDDLE	r4, r5, r2, r3, r12

	ldmia	r1!, {r2, r3}
	ldr		r6, [r0, #128]
	ldr		r7, [r0, #132]
	TWIDDLE	r6, r7, r2, r3, r12

	ldmia	r1!, {r2, r3}
	ldr		r8, [r0, #192]
	ldr		r9, [r0, #196]
	TWIDDLE	r8, r9, r2, r3, r12

	ldr		r2, [r0, #0]
	ldr		r3, [r0, #4]

	add		r12, r6, r8
	sub		r8, r6, r8
	sub		lr, r9, r7
	add		r9, r9, r7

	rsb		r6, r4, r2, asr #2
	rsb		r7, r5, r3, asr #2
	add		r4, r4, r2, asr #2
	add		r5, r5, r3, asr #2

	add		r2, r4, r12
	add		r3, r5, r9
	str		r2, [r0, #0]
	str		r3, [r0, #4]
	sub		r2, r6, lr
	sub		r3, r7, r8
	str		r2, [r0, #64]
	str		r3, [r0, #68]
	sub		r2, r4, r12
	sub		r3, r5, r9
	str		r2, [r0, #128]
	str		r3, [r0, #132]
	add		r2, r6, lr
	add		r3, r7, r8
	str		r2, [r0, #192]
	str		r3, [r0, #196]

	add		r0, r0, #8
	subs	r10, r10, #1
	bne		2b

	ldmfd	sp!, {r4-r11, pc}
	.ltorg
	.size raac_FFT32C, . - raac_FFT32C

#endif
