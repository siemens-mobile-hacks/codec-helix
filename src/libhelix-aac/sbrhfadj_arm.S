/*
 * Gain, noise and sinusoids of high-quality SBR for ARMv5TE (C version: ApplyGainBands in sbrhfadj.c).
 */

#if defined(HELIX_AAC_ARM_ASM)

	.syntax unified
	.arm
	.text

/*
 * int ApplyGainBands(int *XBuf, const int *gFilt, const int *qFilt, const int *sm, int count, const int *noise,
 *	int sinIndex, int band)
 *
 * r0 = XBuf, r1 = gFilt, r2 = sm, r3 = bands left, r4 = noise, r5 = guard bit mask, lr = qFilt, r10, r11 = what comes
 * on top of the band: noise or a sinusoid
 */
	.global raac_ApplyGainBands
	.type raac_ApplyGainBands, %function
raac_ApplyGainBands:
	push	{r1, r4-r11, lr}			/* [sp] = gFilt */
	mov		lr, r2
	mov		r2, r3
	ldr		r3, [sp, #40]
	ldr		r4, [sp, #44]
	mov		r5, #0

1:
	ldr		r7, [r2], #4
	ldr		r6, [lr], #4
	cmp		r7, #0
	bne		4f
	ldmia	r4!, {r8, r9}
	smull	r12, r10, r6, r8
	smull	r12, r11, r6, r9
	mov		r10, r10, asr #8
	mov		r11, r11, asr #8

2:
	ldmia	r0, {r8, r9}
	ldr		r6, [r1], #4
	smull	r12, r7, r6, r8
	smull	r12, r8, r6, r9
	eor		r12, r7, r7, asr #31
	eor		r9, r8, r8, asr #31
	orr		r12, r12, r9
	movs	r12, r12, lsr #22			/* a product of 2^30 or more after the shift by 8? */
	bne		6f
	add		r9, r11, r8, lsl #8
	add		r8, r10, r7, lsl #8

3:
	stmia	r0!, {r8, r9}
	eor		r12, r8, r8, asr #31
	sub		r12, r12, r8, asr #31
	orr		r5, r5, r12
	eor		r12, r9, r9, asr #31
	sub		r12, r12, r9, asr #31
	orr		r5, r5, r12
	subs	r3, r3, #1
	bne		1b
	mov		r0, r5
	pop		{r1, r4-r11, pc}

/* a sinusoid r7 and no noise; sinIndex 0: re, 1: im, 2: -re, 3: -im; im alternates with the bands */
4:
	ldr		r12, [sp, #48]
	add		r4, r4, #8
	tst		r12, #2
	rsbne	r7, r7, #0
	tst		r12, #1
	bne		5f
	mov		r10, r7
	mov		r11, #0
	b		2b

5:
	ldr		r8, [sp, #52]				/* band of gFilt[0] */
	ldr		r12, [sp]
	sub		r12, r1, r12
	add		r12, r8, r12, lsr #2
	tst		r12, #1
	rsbne	r7, r7, #0
	mov		r10, #0
	mov		r11, r7
	b		2b

/* limits the products to +-2^30 */
6:
	.irp	reg, r7, r8
	mov		r12, \reg, asr #31
	cmp		r12, \reg, asr #22
	moveq	\reg, \reg, lsl #8
	eorne	r12, r12, #0xC0000000
	mvnne	\reg, r12
	.endr
	add		r9, r11, r8
	add		r8, r10, r7
	b		3b
	.size raac_ApplyGainBands, . - raac_ApplyGainBands

#endif
