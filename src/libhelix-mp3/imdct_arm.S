#if defined(HELIX_MP3_ARM_ASM)
/*
 * IMDCT36 of imdct.c for ARMv5TE in its common case: long blocks with window type 0 before and now, and at least 7
 * guard bits (no input scaling); the same arithmetic as the C version, including the frequency inversion of
 * FreqInvertRescale for odd blocks, and AntiAlias of imdct.c. Every smull keeps RdHi, RdLo and Rm apart, as ARMv5
 * requires.
 *
 * int IMDCT36Fast(int *xCurr, int *xPrev, int *y, int blockIdx): returns mOut
 * void AntiAliasFast(int *x, int nBfly), nBfly > 0
 */
	.syntax unified
	.arm
	.text

	.equ NBANDS_BYTES, 32 * 4
	.equ C9_0, 0x6ed9eba1
	.equ C9_1, 0x620dbe8b
	.equ C9_2, 0x163a1a7e
	.equ C9_3, 0x5246dd49
	.equ C9_4, 0x7e0e2e32

	/* stack frame: xBuf[18], xPrev, y, blockIdx */
	.equ FRAME_XPREV, 18 * 4
	.equ FRAME_Y, 19 * 4
	.equ FRAME_BLOCK, 20 * 4
	.equ FRAME_BYTES, 21 * 4

	/* idct9 of imdct.c on xBuf[b .. b + 8], in place */
	.macro IDCT9 b
	ldr		r1, [sp, #(4 * (\b + 1))]		/* x1 */
	ldr		r5, [sp, #(4 * (\b + 5))]		/* x5 */
	ldr		r7, [sp, #(4 * (\b + 7))]		/* x7 */
	ldr		r12, =C9_0
	add		r3, r1, r5						/* a3 */
	sub		r2, r1, r5						/* a2 */
	add		r1, r1, r7						/* a7 */
	sub		r2, r2, r7						/* a10 */
	sub		r9, r3, r1						/* a9 */
	smull	r0, r10, r12, r2				/* m3 */
	ldr		r12, =C9_3
	smull	r0, r11, r12, r9				/* m9 */
	smull	r0, r3, r12, r3					/* m11 */
	ldr		r12, =C9_4
	smull	r0, r1, r12, r1					/* m10 */
	smull	r0, r9, r12, r9					/* m12 */
	add		r11, r11, r1					/* a19 >> 1 */
	sub		r3, r3, r9						/* a20 >> 1 */

	ldr		r2, [sp, #(4 * (\b + 2))]		/* x2 */
	ldr		r4, [sp, #(4 * (\b + 4))]		/* x4 */
	ldr		r8, [sp, #(4 * (\b + 8))]		/* x8 */
	ldr		r12, =C9_1
	add		r5, r2, r4						/* a5 */
	sub		r4, r2, r4						/* a4 */
	add		r2, r2, r8						/* a6 */
	sub		r4, r4, r8						/* a11 */
	sub		r8, r2, r5						/* a8 */
	smull	r0, r6, r12, r5					/* m5 */
	smull	r0, r7, r12, r8					/* m7 */
	ldr		r12, =C9_2
	smull	r0, r2, r12, r2					/* m6 */
	smull	r0, r5, r12, r5					/* m8 */
	add		r6, r6, r2						/* a16 >> 1 */
	sub		r7, r7, r5						/* a17 >> 1 */
	add		r8, r6, r7						/* a18 >> 1 */

	ldr		r1, [sp, #(4 * (\b + 0))]		/* x0 */
	ldr		r9, [sp, #(4 * (\b + 6))]		/* x6 */
	ldr		r2, [sp, #(4 * (\b + 3))]		/* x3 */
	ldr		r12, =C9_0
	sub		r5, r1, r9						/* a1 */
	add		r1, r1, r9, asr #1				/* a12 */
	smull	r0, r2, r12, r2					/* m1 */
	add		r9, r5, r4, asr #1				/* a15 */
	sub		r5, r5, r4						/* x4 = a1 - a11 */
	str		r5, [sp, #(4 * (\b + 4))]
	add		r12, r1, r2, lsl #1				/* a13 */
	sub		r1, r1, r2, lsl #1				/* a14 */
	add		r0, r9, r10, lsl #1				/* x1 = a15 + 2 m3 */
	sub		r9, r9, r10, lsl #1				/* x7 = a15 - 2 m3 */
	str		r0, [sp, #(4 * (\b + 1))]
	str		r9, [sp, #(4 * (\b + 7))]
	add		r0, r12, r6, lsl #1				/* a22 */
	add		r0, r0, r11, lsl #1				/* x0 = a22 + a19 */
	str		r0, [sp, #(4 * (\b + 0))]
	add		r0, r1, r6, lsl #1				/* a23 */
	sub		r0, r0, r11, lsl #1				/* x8 = a23 - a19 */
	str		r0, [sp, #(4 * (\b + 8))]
	add		r0, r1, r7, lsl #1				/* a24 */
	add		r0, r0, r3, lsl #1				/* x2 = a24 + a20 */
	str		r0, [sp, #(4 * (\b + 2))]
	mov		r3, r3, lsl #1					/* a20 */
	sub		r9, r3, r11, lsl #1				/* a21 = a20 - a19 */
	sub		r0, r1, r8, lsl #1				/* a26 */
	sub		r0, r0, r9						/* x3 = a26 - a21 */
	str		r0, [sp, #(4 * (\b + 3))]
	sub		r0, r12, r8, lsl #1				/* a27 */
	add		r0, r0, r9						/* x5 = a27 + a21 */
	str		r0, [sp, #(4 * (\b + 5))]
	add		r0, r12, r7, lsl #1				/* a25 */
	sub		r0, r0, r3						/* x6 = a25 - a20 */
	str		r0, [sp, #(4 * (\b + 6))]
	.endm

	/* output pair i: r0 xPrev, r1 y, r2 c18, r3 fastWin36, r4 mOut; flags NE for odd blocks */
	.macro OUT36 i
	ldr		r5, [r2, #(4 * (8 - \i))]		/* c */
	ldr		r6, [sp, #(4 * (17 - \i))]		/* xo */
	ldr		r7, [sp, #(4 * (8 - \i))]		/* xe */
	ldr		r8, [r0, #(4 * \i)]				/* xPrev[i] */
	smull	r12, r6, r5, r6					/* xo = 2 c18 xOdd */
	ldr		r9, [r3, #(8 * \i)]
	ldr		r10, [r3, #(8 * \i + 4)]
	add		r11, r6, r7, asr #2
	sub		r6, r6, r7, asr #2				/* d = xo - xe */
	str		r11, [r0, #(4 * \i)]			/* xPrev[i] = xe + xo */
	add		r7, r8, r6
	rsb		r7, r7, #0						/* t = s - d, s = -xPrev[i] */
	smull	r12, r5, r9, r7
	smull	r12, r11, r10, r7
	add		r6, r6, r5, lsl #2				/* yLo */
	rsb		r8, r8, r11, lsl #2				/* yHi */
	eor		r9, r6, r6, asr #31
	sub		r9, r9, r6, asr #31
	orr		r4, r4, r9
	eor		r9, r8, r8, asr #31
	sub		r9, r9, r8, asr #31
	orr		r4, r4, r9
	.if \i & 1
	rsbne	r6, r6, #0						/* frequency inversion of odd samples in odd blocks */
	.else
	rsbne	r8, r8, #0
	.endif
	str		r6, [r1, #(NBANDS_BYTES * \i)]
	str		r8, [r1, #(NBANDS_BYTES * (17 - \i))]
	.endm

	/* butterfly i of AntiAlias: x[-1 - i] and x[i] with csa[i] */
	.macro ABFLY i
	ldmia	r2!, {r4, r5}					/* c0, c1 */
	ldr		r6, [r0, #(-4 * (1 + \i))]		/* a0 */
	ldr		r7, [r0, #(4 * \i)]				/* b0 */
	smull	r8, r9, r4, r6
	smull	r8, r10, r5, r7
	smull	r8, r11, r4, r7
	smull	r8, lr, r5, r6
	sub		r9, r9, r10
	add		r11, r11, lr
	mov		r9, r9, lsl #1
	mov		r11, r11, lsl #1
	str		r9, [r0, #(-4 * (1 + \i))]
	str		r11, [r0, #(4 * \i)]
	.endm

/* void AntiAliasFast(int *x, int nBfly): AntiAlias of imdct.c, nBfly > 0 */
	.global xmp3_AntiAliasFast
	.type xmp3_AntiAliasFast, %function
xmp3_AntiAliasFast:
	stmfd	sp!, {r4-r11, lr}
	ldr		r3, =xmp3_csa
1:
	add		r0, r0, #(18 * 4)
	mov		r2, r3
	.irp i, 0, 1, 2, 3, 4, 5, 6, 7
	ABFLY	\i
	.endr
	subs	r1, r1, #1
	bne		1b
	ldmfd	sp!, {r4-r11, pc}
	.ltorg
	.size xmp3_AntiAliasFast, . - xmp3_AntiAliasFast

	.global xmp3_IMDCT36Fast
	.type xmp3_IMDCT36Fast, %function
xmp3_IMDCT36Fast:
	stmfd	sp!, {r4-r11, lr}
	sub		sp, sp, #FRAME_BYTES
	str		r1, [sp, #FRAME_XPREV]
	str		r2, [sp, #FRAME_Y]
	str		r3, [sp, #FRAME_BLOCK]

	mov		r4, #0							/* acc1 */
	mov		r5, #0							/* acc2 */
	.irp i, 8, 7, 6, 5, 4, 3, 2, 1, 0
	ldr		r6, [r0, #(4 * (2 * \i + 1))]
	ldr		r7, [r0, #(4 * (2 * \i))]
	rsb		r4, r4, r6
	rsb		r5, r5, r4
	rsb		r4, r4, r7
	.if \i == 0
	mov		r5, r5, asr #1					/* xEven[0] and xOdd[0] scaled by 0.5 */
	mov		r4, r4, asr #1
	.endif
	str		r5, [sp, #(4 * (\i + 9))]		/* odd */
	str		r4, [sp, #(4 * \i)]				/* even */
	.endr

	IDCT9	0
	IDCT9	9

	ldr		r0, [sp, #FRAME_XPREV]
	ldr		r1, [sp, #FRAME_Y]
	ldr		r3, [sp, #FRAME_BLOCK]
	ldr		r2, =xmp3_c18
	tst		r3, #1
	ldr		r3, =xmp3_fastWin36
	mov		r4, #0
	.irp i, 0, 1, 2, 3, 4, 5, 6, 7, 8
	OUT36	\i
	.endr

	mov		r0, r4
	add		sp, sp, #FRAME_BYTES
	ldmfd	sp!, {r4-r11, pc}
	.ltorg
	.size xmp3_IMDCT36Fast, . - xmp3_IMDCT36Fast

#endif
