/*
 * Baseline parametric stereo decoder (ISO/IEC 14496-3 8.6.4, HE-AAC v2) for the Helix SBR decoder.
 * 20 stereo bands (34-band parameters are mapped to 20), IID and ICC only: IPD/OPD are not part of baseline PS.
 * Works in place on the SBR QMF buffer, time slot by time slot.
 */

#ifndef _PS_H
#define _PS_H

#include "aaccommon.h"
#include "assembly.h"
#include "bitstream.h"

#define EXTENSION_ID_PS		2
#define PS_BANDS			71		/* hybrid subbands: 10 from QMF bands 0..2, then QMF bands 3..63 */
#define PS_PAR_BANDS		20
#define PS_MAX_PAR			34
#define PS_MAX_ENV			5
#define PS_ALLPASS_BANDS	30
#define PS_SHORT_DELAY_BAND	42
#define PS_DECAY_CUTOFF		10
#define PS_HIST				16		/* power of two > longest delay (14 slots) */
#define PS_HIST_SHORT		4		/* power of two > all-pass input delay (2 slots) */
#define PS_AP_HIST			8		/* power of two > longest all-pass link delay (5 slots) */
#define PS_SLOTS			32
#define PS_HYBRID_LOOKAHEAD	6

#define ParsePSData				STATNAME(ParsePSData)
#define ApplyPSBegin			STATNAME(ApplyPSBegin)
#define ApplyPSSlot				STATNAME(ApplyPSSlot)
#define ApplyPSEnd				STATNAME(ApplyPSEnd)
#define FindPSPeak				STATNAME(FindPSPeak)
#define AnalyzePSSlot			STATNAME(AnalyzePSSlot)
#define InitPS					STATNAME(InitPS)
#define PSDecorrelateBands		STATNAME(PSDecorrelateBands)
#define PSCollectMagnitudes		STATNAME(PSCollectMagnitudes)
#define PSSumPower				STATNAME(PSSumPower)
#define PSHybridAnalysis8		STATNAME(PSHybridAnalysis8)
#define PSTransientGains		STATNAME(PSTransientGains)
#define ResetPSProcessing		STATNAME(ResetPSProcessing)
#define psMixHA					STATNAME(psMixHA)
#define psMixHB					STATNAME(psMixHB)
#define psHybrid8				STATNAME(psHybrid8)
#define psHybrid2				STATNAME(psHybrid2)
#define psAllpass				STATNAME(psAllpass)
#define psPeakDecayFactor		STATNAME(psPeakDecayFactor)
#define psRecip					STATNAME(psRecip)
#define psHuff_iid_df1			STATNAME(psHuff_iid_df1)
#define psHuff_iid_dt1			STATNAME(psHuff_iid_dt1)
#define psHuff_iid_df0			STATNAME(psHuff_iid_df0)
#define psHuff_iid_dt0			STATNAME(psHuff_iid_dt0)
#define psHuff_icc_df			STATNAME(psHuff_icc_df)
#define psHuff_icc_dt			STATNAME(psHuff_icc_dt)

typedef struct _PSHuffCode {
	unsigned int code;		/* left-aligned to 32 bits */
	unsigned char len;
	signed char value;
} PSHuffCode;

/* transient detector, energies of the full-precision power */
typedef struct _PSTransients {
	Word64 peakDecayNrg[PS_PAR_BANDS];
	Word64 powerSmooth[PS_PAR_BANDS];
	Word64 peakDecayDiffSmooth[PS_PAR_BANDS];
} PSTransients;

typedef struct _PSInfoPS {
	/* bitstream state */
	int seen;				/* PS data found in the stream: output is stereo from now on */
	int enable;				/* stereo output wanted; otherwise the mono core signal is output */
	int resetPending;		/* processing history is stale (PS was off): restart it */
	int start;				/* a PS header has been received */
	int enableIID;
	int iidQuant;
	int nrIIDPar;
	int enableICC;
	int iccMode;
	int nrICCPar;
	int enableExt;
	int numEnv;
	int numEnvOld;
	int borderPos[PS_MAX_ENV + 1];
	signed char iidPar[PS_MAX_ENV][PS_MAX_PAR];
	signed char iccPar[PS_MAX_ENV][PS_MAX_PAR];

	/* processing state */
	int hPrev[PS_PAR_BANDS][4];							/* mixing matrix at the end of the previous frame, Q30 */
	PSTransients transients;
	int histPos;
	int kTopPrev;
	int hybridIn[3][PS_HYBRID_LOOKAHEAD + PS_SLOTS + PS_HYBRID_LOOKAHEAD][2];
	int sHistShort[PS_BANDS][PS_HIST_SHORT][2];			/* s of the last slots: all-pass (2) and short delay (1) bands */
	int sHistLong[PS_SHORT_DELAY_BAND - PS_ALLPASS_BANDS][PS_HIST][2];	/* 14 slot delay bands */
	int apHist[PS_ALLPASS_BANDS][3][PS_AP_HIST][2];

	/* current frame, between ApplyPSBegin and ApplyPSEnd */
	signed char iid20[PS_MAX_ENV][PS_PAR_BANDS];
	signed char icc20[PS_MAX_ENV][PS_PAR_BANDS];
	int h[PS_PAR_BANDS][4];
	int hStep[PS_PAR_BANDS][4];
	unsigned int h02[PS_PAR_BANDS];
	unsigned int h13[PS_PAR_BANDS];
	unsigned char movingBands[PS_PAR_BANDS];
	int nMoving;
	int env;
	int kTop;
	int RRow[64][2];									/* right channel QMF samples of the current slot */
} PSInfoPS;

void InitPS(PSInfoPS *ps);
void ResetPSProcessing(PSInfoPS *ps);
int ParsePSData(BitStreamInfo *bsi, PSInfoPS *ps, int bitsLeft);
void ApplyPSBegin(PSInfoPS *ps, int (*XBuf)[XBUF_BANDS][2], int qmfBands);
void ApplyPSSlot(PSInfoPS *ps, int (*XBuf)[XBUF_BANDS][2], int n);
void ApplyPSEnd(PSInfoPS *ps);
#ifdef HELIX_AAC_DSP
unsigned int FindPSPeak(const PSInfoPS *ps, int (*XBuf)[XBUF_BANDS][2], int qmfBands);
void AnalyzePSSlot(PSInfoPS *ps, int (*XBuf)[XBUF_BANDS][2], int n, int (*s)[2], int *gain);
#endif

extern const int psMixHA[46][8][4];
extern const int psMixHB[46][8][4];
extern const unsigned int psHybrid8[8][7];
extern const int psHybrid2[7];
extern const unsigned int psAllpass[PS_ALLPASS_BANDS][11];
extern const int psPeakDecayFactor;
extern const int psRecip[33];
extern const PSHuffCode psHuff_iid_df1[61];
extern const PSHuffCode psHuff_iid_dt1[61];
extern const PSHuffCode psHuff_iid_df0[29];
extern const PSHuffCode psHuff_iid_dt0[29];
extern const PSHuffCode psHuff_icc_df[15];
extern const PSHuffCode psHuff_icc_dt[15];

#endif	/* _PS_H */
