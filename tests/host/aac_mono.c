// Decodes an AAC (ADTS) file into mono with AACSetDownmix(), straight through the C API.
//
//   aac_mono input.aac out.pcm [period]
//
// With a period, downmix is switched on and off every period frames; the stereo frames are averaged here, so the
// output is always mono and comparable with the mean of a stereo reference across the switches.
#include <stdio.h>
#include <stdlib.h>
#include "aacdec.h"

int main(int argc, char **argv)
{
	if (argc != 3 && argc != 4) {
		fprintf(stderr, "usage: aac_mono input.aac out.pcm [period]\n");
		return 2;
	}
	int period = argc == 4 ? atoi(argv[3]) : 0;
	FILE *f = fopen(argv[1], "rb");
	FILE *out = fopen(argv[2], "wb");
	if (!f || !out) {
		perror("open");
		return 2;
	}
	fseek(f, 0, SEEK_END);
	long size = ftell(f);
	fseek(f, 0, SEEK_SET);
	unsigned char *in = malloc(size);
	if (!in || fread(in, 1, size, f) != (size_t)size)
		return 2;
	fclose(f);

	HAACDecoder dec = AACInitDecoder();
	if (AACSetDownmix(dec, 1)) {
		fprintf(stderr, "AACSetDownmix failed\n");
		return 1;
	}
	static short pcm[2048 * 2];
	unsigned char *p = in;
	int left = (int)size;
	for (int frame = 0;; frame++) {
		if (period && AACSetDownmix(dec, (frame / period) % 2 == 0)) {
			fprintf(stderr, "AACSetDownmix failed\n");
			return 1;
		}
		int off = AACFindSyncWord(p, left);
		if (off < 0)
			break;
		p += off;
		left -= off;
		int err = AACDecode(dec, &p, &left, pcm);
		if (err == ERR_AAC_INDATA_UNDERFLOW)
			break;
		if (err) {
			p++;
			left--;
			continue;
		}
		AACFrameInfo fi;
		AACGetLastFrameInfo(dec, &fi);
		if (!period && fi.nChans != 1) {
			fprintf(stderr, "downmix gave %d channels\n", fi.nChans);
			return 1;
		}
		int n = fi.outputSamps / fi.nChans;
		if (fi.nChans == 2) {
			for (int i = 0; i < n; i++)
				pcm[i] = (short)((pcm[2 * i] + pcm[2 * i + 1]) >> 1);
		}
		fwrite(pcm, sizeof(short), n, out);
	}
	AACFreeDecoder(dec);
	free(in);
	fclose(out);
	return 0;
}
