// Encodes 16-bit stereo PCM into HE-AAC (SBR) or HE-AAC v2 (SBR + parametric stereo) ADTS with libfdk-aac;
// ffmpeg's own AAC encoder makes AAC-LC only.
//
//   he_aac_encode v1|v2 samplerate bitrate in.pcm out.aac
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <fdk-aac/aacenc_lib.h>

int main(int argc, char **argv)
{
	if (argc != 6 || (strcmp(argv[1], "v1") && strcmp(argv[1], "v2"))) {
		fprintf(stderr, "usage: he_aac_encode v1|v2 samplerate bitrate in.pcm out.aac\n");
		return 2;
	}
	int aot = strcmp(argv[1], "v1") ? AOT_PS : AOT_SBR;
	FILE *in = fopen(argv[4], "rb");
	FILE *out = fopen(argv[5], "wb");
	if (!in || !out) {
		perror("open");
		return 1;
	}

	HANDLE_AACENCODER enc;
	if (aacEncOpen(&enc, 0, 2) != AACENC_OK)
		return 1;
	if (aacEncoder_SetParam(enc, AACENC_AOT, aot) != AACENC_OK ||
			aacEncoder_SetParam(enc, AACENC_SAMPLERATE, atoi(argv[2])) != AACENC_OK ||
			aacEncoder_SetParam(enc, AACENC_CHANNELMODE, MODE_2) != AACENC_OK ||
			aacEncoder_SetParam(enc, AACENC_BITRATE, atoi(argv[3])) != AACENC_OK ||
			aacEncoder_SetParam(enc, AACENC_TRANSMUX, TT_MP4_ADTS) != AACENC_OK ||
			aacEncEncode(enc, NULL, NULL, NULL, NULL) != AACENC_OK) {
		fprintf(stderr, "encoder setup failed\n");
		return 1;
	}

	static short pcm[2048 * 2];
	static unsigned char buf[8192];
	for (;;) {
		int n = (int)fread(pcm, sizeof(short), 2048 * 2, in);
		void *inPtr = pcm, *outPtr = buf;
		int inId = IN_AUDIO_DATA, outId = OUT_BITSTREAM_DATA;
		int inSize = n * (int)sizeof(short), inElSize = sizeof(short), outSize = sizeof(buf), outElSize = 1;
		AACENC_BufDesc inDesc = { 1, &inPtr, &inId, &inSize, &inElSize };
		AACENC_BufDesc outDesc = { 1, &outPtr, &outId, &outSize, &outElSize };
		AACENC_InArgs inArgs = { n > 0 ? n : -1, 0 };
		AACENC_OutArgs outArgs;
		AACENC_ERROR err = aacEncEncode(enc, &inDesc, &outDesc, &inArgs, &outArgs);
		if (err == AACENC_ENCODE_EOF)
			break;
		if (err != AACENC_OK) {
			fprintf(stderr, "encode failed: %d\n", err);
			return 1;
		}
		fwrite(buf, 1, outArgs.numOutBytes, out);
	}
	aacEncClose(&enc);
	fclose(in);
	fclose(out);
	return 0;
}
