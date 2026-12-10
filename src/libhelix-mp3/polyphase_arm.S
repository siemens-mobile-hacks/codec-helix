#if defined(HELIX_MP3_ARM_ASM)

@/* ***** BEGIN LICENSE BLOCK ***** 
@ * Version: RCSL 1.0/RPSL 1.0 
@ *  
@ * Portions Copyright (c) 1995-2002 RealNetworks, Inc. All Rights Reserved. 
@ *      
@ * The contents of this file, and the files included with this file, are 
@ * subject to the current version of the RealNetworks Public Source License 
@ * Version 1.0 (the "RPSL") available at 
@ * http://www.helixcommunity.org/content/rpsl unless you have licensed 
@ * the file under the RealNetworks Community Source License Version 1.0 
@ * (the "RCSL") available at http://www.helixcommunity.org/content/rcsl, 
@ * in which case the RCSL will apply. You may also obtain the license terms 
@ * directly from RealNetworks.  You may not use this file except in 
@ * compliance with the RPSL or, if you have a valid RCSL with RealNetworks 
@ * applicable to this file, the RCSL.  Please see the applicable RPSL or 
@ * RCSL for the rights, obligations and limitations governing use of the 
@ * contents of the file.  
@ *  
@ * This file is part of the Helix DNA Technology. RealNetworks is the 
@ * developer of the Original Code and owns the copyrights in the portions 
@ * it created. 
@ *  
@ * This file, and the files included with this file, is distributed and made 
@ * available on an 'AS IS' basis, WITHOUT WARRANTY OF ANY KIND, EITHER 
@ * EXPRESS OR IMPLIED, AND REALNETWORKS HEREBY DISCLAIMS ALL SUCH WARRANTIES, 
@ * INCLUDING WITHOUT LIMITATION, ANY WARRANTIES OF MERCHANTABILITY, FITNESS 
@ * FOR A PARTICULAR PURPOSE, QUIET ENJOYMENT OR NON-INFRINGEMENT. 
@ * 
@ * Technology Compatibility Kit Test Suite(s) Location: 
@ *    http://www.helixcommunity.org/content/tck 
@ * 
@ * Contributor(s): 
@ *  
@ * ***** END LICENSE BLOCK ***** */ 

@ PolyphaseMono and PolyphaseInterleaved of polyphase.c for ARM (asmpoly_gcc.s of the Helix MP3 decoder). The original
@ places them in .data, faster when that runs from RAM; here they are in .text.
	.text

@ one channel, PCM output samples \step bytes apart
	.equ	VBUF_ROW_BYTES, 32 * 4

	.macro POLYPHASE_CHANNEL name, step, step_shift
	.GLOBAL \name
\name:
	STMFD    r13!,{r4-r11,r14}
	SUB      r13,r13,#8
	STR      r0,[r13,#4]
	MOV      r4,#0x2000000
	MOV      r5,#0
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#0]
	LDR      r3,[r1,#0x5c]
	RSB      r14,r14,#0
	SMLAL    r4,r5,r0,r12
	SMLAL    r4,r5,r3,r14
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#4]
	LDR      r3,[r1,#0x58]
	RSB      r14,r14,#0
	SMLAL    r4,r5,r0,r12
	SMLAL    r4,r5,r3,r14
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#8]
	LDR      r3,[r1,#0x54]
	RSB      r14,r14,#0
	SMLAL    r4,r5,r0,r12
	SMLAL    r4,r5,r3,r14
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#0xc]
	LDR      r3,[r1,#0x50]
	RSB      r14,r14,#0
	SMLAL    r4,r5,r0,r12
	SMLAL    r4,r5,r3,r14
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#0x10]
	LDR      r3,[r1,#0x4c]
	RSB      r14,r14,#0
	SMLAL    r4,r5,r0,r12
	SMLAL    r4,r5,r3,r14
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#0x14]
	LDR      r3,[r1,#0x48]
	RSB      r14,r14,#0
	SMLAL    r4,r5,r0,r12
	SMLAL    r4,r5,r3,r14
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#0x18]
	LDR      r3,[r1,#0x44]
	RSB      r14,r14,#0
	SMLAL    r4,r5,r0,r12
	SMLAL    r4,r5,r3,r14
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#0x1c]
	LDR      r3,[r1,#0x40]
	RSB      r14,r14,#0
	SMLAL    r4,r5,r0,r12
	SMLAL    r4,r5,r3,r14
	LDR      r0,[r13,#4]
	MOV      r14,#0x7f00
	ORR      r14,r14,#0xff
	MOV      r4,r4,LSR #26
	ORR      r4,r4,r5,LSL #6
	MOV      r12,r4,ASR #31
	CMP      r12,r4,ASR #15
	EORNE    r4,r12,r14
	STRH     r4,[r0,#0]
	ADD      r2,r2,#0x3c0
	ADD      r1,r1,#(16 * VBUF_ROW_BYTES)
	MOV      r4,#0x2000000
	MOV      r5,#0
	LDR      r12,[r2],#4
	LDR      r0,[r1,#0]
	SMLAL    r4,r5,r0,r12
	LDR      r12,[r2],#4
	LDR      r0,[r1,#4]
	SMLAL    r4,r5,r0,r12
	LDR      r12,[r2],#4
	LDR      r0,[r1,#8]
	SMLAL    r4,r5,r0,r12
	LDR      r12,[r2],#4
	LDR      r0,[r1,#0xc]
	SMLAL    r4,r5,r0,r12
	LDR      r12,[r2],#4
	LDR      r0,[r1,#0x10]
	SMLAL    r4,r5,r0,r12
	LDR      r12,[r2],#4
	LDR      r0,[r1,#0x14]
	SMLAL    r4,r5,r0,r12
	LDR      r12,[r2],#4
	LDR      r0,[r1,#0x18]
	SMLAL    r4,r5,r0,r12
	LDR      r12,[r2],#4
	LDR      r0,[r1,#0x1c]
	SMLAL    r4,r5,r0,r12
	LDR      r0,[r13,#4]
	MOV      r14,#0x7f00
	ORR      r14,r14,#0xff
	MOV      r4,r4,LSR #26
	ORR      r4,r4,r5,LSL #6
	MOV      r12,r4,ASR #31
	CMP      r12,r4,ASR #15
	EORNE    r4,r12,r14
	STRH     r4,[r0,#(16 * \step)]
	SUB      r2,r2,#0x3e0
	SUB      r1,r1,#(15 * VBUF_ROW_BYTES)
	MOV      r12,#0xf
	ADD      r0,r0,#\step
\name\()_loop:
	STR      r12,[r13,#0]
	STR      r0,[r13,#4]
	MOV      r4,#0x2000000
	MOV      r6,#0x2000000
	MOV      r5,#0
	MOV      r7,#0
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#0]
	LDR      r3,[r1,#0x5c]
	SMLAL    r4,r5,r0,r12
	SMLAL    r6,r7,r0,r14
	RSB      r14,r14,#0
	SMLAL    r4,r5,r3,r14
	SMLAL    r6,r7,r3,r12
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#4]
	LDR      r3,[r1,#0x58]
	SMLAL    r4,r5,r0,r12
	SMLAL    r6,r7,r0,r14
	RSB      r14,r14,#0
	SMLAL    r4,r5,r3,r14
	SMLAL    r6,r7,r3,r12
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#8]
	LDR      r3,[r1,#0x54]
	SMLAL    r4,r5,r0,r12
	SMLAL    r6,r7,r0,r14
	RSB      r14,r14,#0
	SMLAL    r4,r5,r3,r14
	SMLAL    r6,r7,r3,r12
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#0xc]
	LDR      r3,[r1,#0x50]
	SMLAL    r4,r5,r0,r12
	SMLAL    r6,r7,r0,r14
	RSB      r14,r14,#0
	SMLAL    r4,r5,r3,r14
	SMLAL    r6,r7,r3,r12
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#0x10]
	LDR      r3,[r1,#0x4c]
	SMLAL    r4,r5,r0,r12
	SMLAL    r6,r7,r0,r14
	RSB      r14,r14,#0
	SMLAL    r4,r5,r3,r14
	SMLAL    r6,r7,r3,r12
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#0x14]
	LDR      r3,[r1,#0x48]
	SMLAL    r4,r5,r0,r12
	SMLAL    r6,r7,r0,r14
	RSB      r14,r14,#0
	SMLAL    r4,r5,r3,r14
	SMLAL    r6,r7,r3,r12
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#0x18]
	LDR      r3,[r1,#0x44]
	SMLAL    r4,r5,r0,r12
	SMLAL    r6,r7,r0,r14
	RSB      r14,r14,#0
	SMLAL    r4,r5,r3,r14
	SMLAL    r6,r7,r3,r12
	LDR      r12,[r2],#4
	LDR      r14,[r2],#4
	LDR      r0,[r1,#0x1c]
	LDR      r3,[r1,#0x40]
	SMLAL    r4,r5,r0,r12
	SMLAL    r6,r7,r0,r14
	RSB      r14,r14,#0
	SMLAL    r4,r5,r3,r14
	SMLAL    r6,r7,r3,r12
	ADD      r1,r1,#VBUF_ROW_BYTES
	LDR      r0,[r13,#4]
	MOV      r14,#0x7f00
	ORR      r14,r14,#0xff
	MOV      r4,r4,LSR #26
	ORR      r4,r4,r5,LSL #6
	MOV      r12,r4,ASR #31
	CMP      r12,r4,ASR #15
	EORNE    r4,r12,r14
	MOV      r6,r6,LSR #26
	ORR      r6,r6,r7,LSL #6
	MOV      r12,r6,ASR #31
	CMP      r12,r6,ASR #15
	EORNE    r6,r12,r14
	LDR      r12,[r13,#0]
	ADD      r14,r0,r12,LSL #(\step_shift + 1)
	STRH     r6,[r14],#2
	STRH     r4,[r0],#\step
	SUBS     r12,r12,#1
	BNE      \name\()_loop
	ADD      r13,r13,#8
	LDMFD    r13!,{r4-r11,pc}
	.endm

#ifdef HELIX_MP3_16BIT_COEFS
@ polyCoef16 (polytabs16.c): smlawb/smlawt sum one product per cycle at the scale of the 64-bit sum >> 20; the rounding
@ constant adds back the mean of the dropped low product bits (PolyphaseChannel16 of polyphase.c)
	.equ	ROUND16_8, (1 << 5) + 4
	.equ	ROUND16_16, (1 << 5) + 8

	.macro CLIP16 sum
	MOV      \sum,\sum,ASR #6
	MOV      r12,\sum,ASR #31
	CMP      r12,\sum,ASR #15
	EORNE    \sum,r12,r14
	.endm

	.macro POLYPHASE_CHANNEL16 name, step, step_shift
	.GLOBAL \name
\name:
	STMFD    r13!,{r4-r11,r14}
	MOV      r14,#0x7f00
	ORR      r14,r14,#0xff

	MOV      r4,#ROUND16_16
	.irp k, 0, 1, 2, 3, 4, 5, 6, 7
	LDR      r8,[r2],#4
	LDR      r10,[r1,#(4 * \k)]
	LDR      r11,[r1,#(4 * (23 - \k))]
	SMLAWB   r4,r10,r8,r4
	SMLAWT   r4,r11,r8,r4
	.endr
	CLIP16 r4
	STRH     r4,[r0,#0]

	ADD      r3,r1,#(16 * VBUF_ROW_BYTES)
	MOV      r4,#ROUND16_8
	.irp k, 0, 1, 2, 3, 4, 5, 6, 7
	LDR      r8,[r2],#4
	LDR      r10,[r3,#(4 * \k)]
	SMLAWB   r4,r10,r8,r4
	.endr
	CLIP16 r4
	STRH     r4,[r0,#(16 * \step)]

	ADD      r1,r1,#VBUF_ROW_BYTES
	ADD      r0,r0,#\step
	MOV      r3,#15
\name\()_loop:
	MOV      r4,#ROUND16_16
	MOV      r6,#ROUND16_16
	.irp k, 0, 1, 2, 3, 4, 5, 6, 7
	LDR      r8,[r2],#4
	LDR      r9,[r2],#4
	LDR      r10,[r1,#(4 * \k)]
	LDR      r11,[r1,#(4 * (23 - \k))]
	SMLAWB   r4,r10,r8,r4
	SMLAWB   r6,r10,r9,r6
	SMLAWT   r4,r11,r8,r4
	SMLAWT   r6,r11,r9,r6
	.endr
	ADD      r1,r1,#VBUF_ROW_BYTES
	CLIP16 r4
	CLIP16 r6
	ADD      r5,r0,r3,LSL #(\step_shift + 1)
	STRH     r6,[r5]
	STRH     r4,[r0],#\step
	SUBS     r3,r3,#1
	BNE      \name\()_loop
	LDMFD    r13!,{r4-r11,pc}
	.endm

	POLYPHASE_CHANNEL16 xmp3_PolyphaseMono, 2, 1
	POLYPHASE_CHANNEL16 xmp3_PolyphaseInterleaved, 4, 2
#else
	POLYPHASE_CHANNEL xmp3_PolyphaseMono, 2, 1
	POLYPHASE_CHANNEL xmp3_PolyphaseInterleaved, 4, 2
#endif

	.END

#endif
