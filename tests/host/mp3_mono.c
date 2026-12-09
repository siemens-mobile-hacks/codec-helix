// Decodes an MP3 file into mono with MP3SetDownmix(), straight through the C API.
//
//   mp3_mono input.mp3 out.pcm
#include <stdio.h>
#include <stdlib.h>
#include "mp3dec.h"

int main(int argc, char **argv)
{
	if (argc != 3) {
		fprintf(stderr, "usage: mp3_mono input.mp3 out.pcm\n");
		return 2;
	}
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

	HMP3Decoder dec = MP3InitDecoder();
	MP3SetDownmix(dec, 1);
	static short pcm[1152 * 2];
	unsigned char *p = in;
	int left = (int)size;
	for (;;) {
		int off = MP3FindSyncWord(p, left);
		if (off < 0)
			break;
		p += off;
		left -= off;
		if (MP3Decode(dec, &p, &left, pcm, 0) != ERR_MP3_NONE) {
			if (left <= 1)
				break;
			p++;
			left--;
			continue;
		}
		MP3FrameInfo fi;
		MP3GetLastFrameInfo(dec, &fi);
		if (fi.nChans != 1) {
			fprintf(stderr, "downmix gave %d channels\n", fi.nChans);
			return 1;
		}
		fwrite(pcm, sizeof(short), fi.outputSamps, out);
	}
	MP3FreeDecoder(dec);
	free(in);
	fclose(out);
	return 0;
}
