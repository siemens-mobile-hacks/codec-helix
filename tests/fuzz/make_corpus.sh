#!/bin/bash
# Creates fuzz seeds (valid AAC and MP3 streams with the 2-byte selector header
# that fuzz_decode.cpp expects) in the given directory.
#
#   tests/fuzz/make_corpus.sh <outdir>
#
# Needs ffmpeg with the built-in aac encoder and libmp3lame.
# HE_AAC_ENCODE=<he_aac_encode binary> adds HE-AAC v1 (SBR) and v2 (parametric stereo) seeds.
set -eu
out=${1:?usage: make_corpus.sh <outdir>}
mkdir -p "$out"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# AAC (ADTS), 1 s stereo; selector byte 0 = AAC, second byte = write() size
ffmpeg -v error -y -f lavfi -i "anoisesrc=d=1:c=pink:a=0.5:seed=1" -ac 2 -ar 44100 \
  -c:a aac -b:a 128k -f adts "$tmp/aac.adts"
ffmpeg -v error -y -f lavfi -i "sine=frequency=440:d=1" -ac 1 -ar 22050 \
  -c:a aac -b:a 32k -f adts "$tmp/aac_mono.adts"
# MP3, 1 s stereo; selector byte 1 = MP3
ffmpeg -v error -y -f lavfi -i "anoisesrc=d=1:c=pink:a=0.5:seed=1" -ac 2 -ar 44100 \
  -c:a libmp3lame -b:a 128k -f mp3 "$tmp/mp3.mp3"

# each seed is written with a different write() size (the second byte)
printf '\x00\x3f' > "$out/aac_chunk64.bin";   cat "$tmp/aac.adts"      >> "$out/aac_chunk64.bin"
printf '\x00\xff' > "$out/aac_chunk256.bin";  cat "$tmp/aac_mono.adts" >> "$out/aac_chunk256.bin"
printf '\x01\x1f' > "$out/mp3_chunk32.bin";   cat "$tmp/mp3.mp3"       >> "$out/mp3_chunk32.bin"
if [ -n "${HE_AAC_ENCODE:-}" ]; then
  ffmpeg -v error -y -f lavfi -i "anoisesrc=d=1:c=pink:a=0.5:seed=1" -f lavfi -i "sine=frequency=440:d=1" \
    -filter_complex "[0][1]amerge=inputs=2" -ac 2 -ar 44100 -f s16le "$tmp/he.pcm"
  "$HE_AAC_ENCODE" v1 44100 48000 "$tmp/he.pcm" "$tmp/he1.adts"
  "$HE_AAC_ENCODE" v2 44100 32000 "$tmp/he.pcm" "$tmp/he2.adts"
  printf '\x00\x7f' > "$out/he_aac_chunk128.bin";    cat "$tmp/he1.adts" >> "$out/he_aac_chunk128.bin"
  printf '\x00\x5f' > "$out/he_aac_v2_chunk96.bin";  cat "$tmp/he2.adts" >> "$out/he_aac_v2_chunk96.bin"
fi
echo "wrote $(ls "$out" | wc -l) seeds to $out"
