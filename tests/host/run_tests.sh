#!/bin/bash
# Host tests for the libhelix AAC/MP3 decoders (no Arduino needed).
#
#   tests/host/run_tests.sh
#
# Optional environment variables:
#   REPORTER_AAC=/path/synthetic-256k.aac   partial-ADTS-frame input (issue #44)
#   AUDIO_TOOLS_DIR=/path/arduino-audio-tools  also syntax-checks the wrapper
#   EXTRA_CFLAGS="-DHELIX_FEATURE_AUDIO_CODEC_AAC_PS -DHELIX_AAC_ARMV5E"  decoder options; with PS the HE-AAC v2
#                                                                         input is checked in stereo
#
# Needs: g++, gcc, ffmpeg (with the built-in aac and libmp3lame), python3 + numpy.
# Optional: libfdk-aac (pkg-config fdk-aac) for the HE-AAC inputs.
set -u
here=$(cd "$(dirname "$0")" && pwd)
src=$(cd "$here/../../src" && pwd)
work=$(mktemp -d)
trap '[ -n "${KEEP_WORK:-}" ] || rm -rf "$work"' EXIT
[ -n "${KEEP_WORK:-}" ] && echo "work dir: $work"
pass=0; fail=0; known=0
ok()   { echo "PASS  $1"; pass=$((pass+1)); }
bad()  { echo "FAIL  $1"; fail=$((fail+1)); }
note() { echo "KNOWN $1"; known=$((known+1)); }
# mean of the two channels of a stereo reference
mono_ref() { python3 -I -c "import numpy as np, sys; s = np.fromfile(sys.argv[1], '<i2').astype(np.int32).reshape(-1, 2); ((s[:, 0] + s[:, 1]) // 2).astype('<i2').tofile(sys.argv[2])" "$1" "$2"; }

CFLAGS="-O2 -w -DUSE_DEFAULT_STDLIB -DHELIX_LOGGING_ACTIVE=0 ${EXTRA_CFLAGS:-}"
CXXFLAGS="-std=gnu++17 -O2 -w -DUSE_DEFAULT_STDLIB -DHELIX_LOGGING_ACTIVE=0 ${EXTRA_CFLAGS:-} -include $here/host_stubs.h -include algorithm -I$src"
[ -n "${EXTRA_CFLAGS:-}" ] && echo "decoder options: $EXTRA_CFLAGS"
sbr_lp=
case " ${EXTRA_CFLAGS:-} " in *" -DHELIX_AAC_SBR_LP "*) sbr_lp=1 ;; esac
# SANITIZE=1: AddressSanitizer + UBSan, any sanitizer report aborts the run
if [ -n "${SANITIZE:-}" ]; then
  # The libhelix C code relies on wrap-around of signed shifts and arithmetic
  # (fixed-point DSP), so those two checks are off for the C sources only.
  # Everything else, including all of our C++ wrapper code, stays checked.
  SAN="-fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -g"
  CFLAGS="$CFLAGS $SAN -fno-sanitize=shift,signed-integer-overflow"
  CXXFLAGS="$CXXFLAGS $SAN"
  echo "sanitizers: ASan + UBSan"
fi

# ---- build ---------------------------------------------------------------
mkdir -p "$work/aac" "$work/mp3"
for f in "$src"/libhelix-aac/*.c; do gcc $CFLAGS -I"$src" -I"$src/libhelix-aac" -c "$f" -o "$work/aac/$(basename "$f" .c).o" || { echo "build failed: $f"; exit 1; }; done
for f in "$src"/libhelix-mp3/*.c; do gcc $CFLAGS -I"$src" -I"$src/libhelix-mp3" -c "$f" -o "$work/mp3/$(basename "$f" .c).o" || { echo "build failed: $f"; exit 1; }; done
g++ $CXXFLAGS -c "$src/utils/helix_memory.cpp" -o "$work/mem.o" || exit 1
g++ $CXXFLAGS "$here/decode_file.cpp" "$work"/aac/*.o "$work/mem.o" "$work"/mp3/*.o -o "$work/decode_file" || { echo "build failed: decode_file"; exit 1; }
gcc $CFLAGS -I"$src" -I"$src/libhelix-aac" -c "$here/aac_mono.c" -o "$work/aac_mono.o" || exit 1
g++ $CXXFLAGS "$work/aac_mono.o" "$work"/aac/*.o "$work/mem.o" -o "$work/aac_mono" || { echo "build failed: aac_mono"; exit 1; }
gcc $CFLAGS -I"$src/libhelix-mp3" -c "$here/mp3_mono.c" -o "$work/mp3_mono.o" || exit 1
g++ $CXXFLAGS "$work/mp3_mono.o" "$work"/mp3/*.o "$work/mem.o" -o "$work/mp3_mono" || { echo "build failed: mp3_mono"; exit 1; }
g++ $CXXFLAGS "$here/offset_check.cpp" "$work"/aac/*.o "$work/mem.o" -o "$work/offset_check" || exit 1
g++ $CXXFLAGS "$here/stall_random.cpp" "$work"/aac/*.o "$work/mem.o" -o "$work/stall_random" || exit 1
# ffmpeg encodes AAC-LC only: the HE-AAC inputs come from libfdk-aac
he_aac=""
if pkg-config --exists fdk-aac 2>/dev/null; then
  gcc -O2 "$here/he_aac_encode.c" $(pkg-config --cflags --libs fdk-aac) -o "$work/he_aac_encode" && he_aac="$work/he_aac_encode"
fi
echo "built decoders from $src"

# ---- inputs --------------------------------------------------------------
ffmpeg -v error -y -f lavfi -i "anoisesrc=d=20:c=pink:a=0.5:seed=1" -f lavfi -i "sine=frequency=440:d=20" \
  -filter_complex "[0][1]amix=inputs=2,aformat=channel_layouts=stereo" -ac 2 -ar 44100 -c:a aac -b:a 256k -f adts "$work/aac256.aac"
ffmpeg -v error -y -i "$work/aac256.aac" -f s16le -ac 2 -ar 44100 "$work/aac256_ref.pcm"
# same signal as the issue #44 reproducer (noise bursts and tones): the partial-frame
# bug only shows up with frames that contain many coefficients
ffmpeg -v error -y -f lavfi -i "aevalsrc=exprs='0.5*(random(0)-0.5)*exp(-mod(t\,0.25)*12)+0.15*sin(2*PI*220*t)+0.12*sin(2*PI*277*t)+0.1*sin(2*PI*330*t)+0.05*sin(2*PI*(2000+1500*sin(t))*t)|0.5*(random(1)-0.5)*exp(-mod(t+0.125\,0.25)*12)+0.15*sin(2*PI*220*t)+0.12*sin(2*PI*330*t)+0.06*sin(2*PI*(4000+3000*sin(1.3*t))*t)':s=44100:d=20" \
  -c:a aac -b:a 256k -f adts "$work/issue44.aac"
ffmpeg -v error -y -f lavfi -i "anoisesrc=d=20:c=pink:a=0.5:seed=1" -ac 2 -ar 32000 -c:a libmp3lame -b:a 320k "$work/mp3_320.mp3"
ffmpeg -v error -y -i "$work/mp3_320.mp3" -f s16le -ac 2 -ar 32000 "$work/mp3_320_ref.pcm"
python3 -I - "$work" <<'PY'
import random, sys
w = sys.argv[1]
random.seed(7)
open(w + "/garbage.bin", "wb").write(bytes(random.randrange(256) for _ in range(300000)))
src = open(w + "/aac256.aac", "rb").read()
offs, pos = [], 0
while pos + 7 <= len(src):
    L = ((src[pos+3] & 3) << 11) | (src[pos+4] << 3) | (src[pos+5] >> 5)
    offs.append((pos, L)); pos += L
p, _ = offs[len(offs) // 3]
for name, newlen in (("len3000", 3000), ("len1500", 1500)):
    d = bytearray(src)
    d[p+3] = (d[p+3] & ~3) | ((newlen >> 11) & 3)
    d[p+4] = (newlen >> 3) & 0xFF
    d[p+5] = (d[p+5] & 0x1F) | ((newlen & 7) << 5)
    open(w + "/%s.aac" % name, "wb").write(bytes(d))
PY
[ -f "$work/len3000.aac" ] || { echo "could not create inputs"; exit 1; }

# ---- tests ---------------------------------------------------------------
"$work/offset_check" >/dev/null && ok "findSynchWord(offset) is absolute" || bad "findSynchWord(offset) is absolute"
"$work/stall_random" >/dev/null && ok "random ADTS-like data never stalls write()" || bad "random ADTS-like data never stalls write()"

"$work/decode_file" aac 1024 "$work/garbage.bin" "$work/g.pcm" >/dev/null && ok "pure garbage never stalls write()" || bad "pure garbage never stalls write()"
for n in len3000 len1500; do
  "$work/decode_file" aac 1024 "$work/$n.aac" "$work/$n.pcm" >/dev/null && ok "corrupt frame length ($n) does not stall" || bad "corrupt frame length ($n) does not stall"
done

# whole-frame reference vs. streaming: must be bit-identical in the common part
"$work/decode_file" aac whole "$work/issue44.aac" "$work/ref_whole.pcm" >/dev/null
for mode in 1024 frame; do
  "$work/decode_file" aac $mode "$work/issue44.aac" "$work/s_$mode.pcm" >/dev/null
  python3 -I "$here/compare_pcm.py" "$work/ref_whole.pcm" "$work/s_$mode.pcm" 2 0 --identical-prefix >/dev/null \
    && ok "AAC write() $mode == whole-frame decode" || bad "AAC write() $mode == whole-frame decode"
done

# clean AAC against ffmpeg
"$work/decode_file" aac 1024 "$work/aac256.aac" "$work/acc_1024.pcm" >/dev/null
python3 -I "$here/compare_pcm.py" "$work/aac256_ref.pcm" "$work/acc_1024.pcm" 2 40 >/dev/null \
  && ok "AAC 256k decodes correctly vs ffmpeg (worst block >= 40 dB)" || bad "AAC 256k decodes correctly vs ffmpeg (worst block >= 40 dB)"

# stereo decoded into mono, also switched every 7 frames (exact across the switches): against ffmpeg's (L + R) / 2;
# the issue #44 signal has different channels
ffmpeg -v error -y -i "$work/issue44.aac" -f s16le -ac 2 -ar 44100 "$work/issue44_ref.pcm"
mono_ref "$work/issue44_ref.pcm" "$work/issue44_mono_ref.pcm"
for period in "" 7; do
  "$work/aac_mono" "$work/issue44.aac" "$work/aac_mono$period.pcm" $period \
    && python3 -I "$here/compare_pcm.py" "$work/issue44_mono_ref.pcm" "$work/aac_mono$period.pcm" 1 70 >/dev/null \
    && ok "AAC downmix to mono${period:+ switched every $period frames} matches ffmpeg (L + R) / 2 (worst block >= 70 dB)" \
    || bad "AAC downmix to mono${period:+ switched every $period frames} matches ffmpeg (L + R) / 2 (worst block >= 70 dB)"
done

# MP3 against ffmpeg and garbage
"$work/decode_file" mp3 1024 "$work/mp3_320.mp3" "$work/mp3.pcm" >/dev/null
python3 -I "$here/compare_pcm.py" "$work/mp3_320_ref.pcm" "$work/mp3.pcm" 2 60 --rate 32000 >/dev/null \
  && ok "MP3 320k decodes correctly vs ffmpeg (worst block >= 60 dB)" || bad "MP3 320k decodes correctly vs ffmpeg (worst block >= 60 dB)"
# stereo decoded into mono: against the mean of ffmpeg's two channels
mono_ref "$work/mp3_320_ref.pcm" "$work/mp3_320_mono_ref.pcm"
"$work/mp3_mono" "$work/mp3_320.mp3" "$work/mp3_mono.pcm" \
  && python3 -I "$here/compare_pcm.py" "$work/mp3_320_mono_ref.pcm" "$work/mp3_mono.pcm" 1 60 --rate 32000 >/dev/null \
  && ok "MP3 downmix to mono matches ffmpeg (L + R) / 2 (worst block >= 60 dB)" || bad "MP3 downmix to mono matches ffmpeg (L + R) / 2 (worst block >= 60 dB)"
"$work/decode_file" mp3 1024 "$work/garbage.bin" "$work/g_mp3.pcm" >/dev/null && ok "MP3 pure garbage never stalls write()" || bad "MP3 pure garbage never stalls write()"

# HE-AAC against ffmpeg: SBR doubles the core rate (44100 Hz output from a 22050 Hz core), the input has different
# channels; HE-AAC v2 codes them as mono plus parametric stereo, so without PS support both channels are the same
if [ -n "$he_aac" ]; then
  ffmpeg -v error -y -f lavfi -i "aevalsrc=exprs='0.4*(random(0)-0.5)*exp(-mod(t\,0.25)*12)+0.15*sin(2*PI*220*t)+0.1*sin(2*PI*330*t)+0.05*sin(2*PI*(5000+3000*sin(t))*t)|0.4*(random(1)-0.5)*exp(-mod(t+0.125\,0.25)*12)+0.15*sin(2*PI*277*t)+0.08*sin(2*PI*440*t)+0.05*sin(2*PI*(7000+3000*sin(1.3*t))*t)':s=44100:d=20" \
    -f s16le "$work/he_in.pcm"
  "$he_aac" v1 44100 48000 "$work/he_in.pcm" "$work/he1.aac"
  ffmpeg -v error -y -i "$work/he1.aac" -f s16le -ac 2 -ar 44100 "$work/he1_ref.pcm"
  "$work/decode_file" aac 1024 "$work/he1.aac" "$work/he1.pcm" >/dev/null
  for c in 0 1; do
    if [ -n "$sbr_lp" ]; then
      # low power SBR in channel pairs (3GPP TS 26.410): ffmpeg decodes high quality SBR, the same below the SBR range
      python3 -I "$here/compare_pcm.py" "$work/he1_ref.pcm" "$work/he1.pcm" 2 70 --channel $c --lowpass 6000 >/dev/null \
        && ok "HE-AAC v1 48k channel $c with low power SBR matches ffmpeg below the SBR range (worst block >= 70 dB)" \
        || bad "HE-AAC v1 48k channel $c with low power SBR matches ffmpeg below the SBR range (worst block >= 70 dB)"
    else
      python3 -I "$here/compare_pcm.py" "$work/he1_ref.pcm" "$work/he1.pcm" 2 70 --channel $c >/dev/null \
        && ok "HE-AAC v1 48k channel $c decodes correctly vs ffmpeg (worst block >= 70 dB)" \
        || bad "HE-AAC v1 48k channel $c decodes correctly vs ffmpeg (worst block >= 70 dB)"
    fi
  done
  # AAC-LC frames after SBR frames in one stream: the core output is then written at the end of the frame
  ffmpeg -v error -y -f lavfi -i "sine=frequency=500:d=3" -ac 2 -ar 22050 -c:a aac -b:a 96k -f adts "$work/lc22.aac"
  cat "$work/he1.aac" "$work/lc22.aac" > "$work/he1_lc.aac"
  "$work/decode_file" aac whole "$work/he1_lc.aac" "$work/he1_lc.pcm" >/dev/null
  "$work/decode_file" aac whole "$work/lc22.aac" "$work/lc22.pcm" >/dev/null
  python3 -I -c "import numpy as np, sys; a = np.fromfile(sys.argv[1], '<i2'); b = np.fromfile(sys.argv[2], '<i2'); t = a[-len(b):]; sys.exit(0 if np.array_equal(t[len(b) // 5:], b[len(b) // 5:]) else 1)" \
    "$work/he1_lc.pcm" "$work/lc22.pcm" \
    && ok "AAC-LC frames after HE-AAC frames decode as on their own" || bad "AAC-LC frames after HE-AAC frames decode as on their own"
  # with low power SBR the mono mix must equal the mean of our own stereo output (the synthesis is linear)
  if [ -n "$sbr_lp" ]; then
    mono_ref "$work/he1.pcm" "$work/he1_mono_ref.pcm"
    mix_ref="the stereo output"
  else
    mono_ref "$work/he1_ref.pcm" "$work/he1_mono_ref.pcm"
    mix_ref="ffmpeg"
  fi
  for period in "" 7; do
    "$work/aac_mono" "$work/he1.aac" "$work/he1_mono$period.pcm" $period \
      && python3 -I "$here/compare_pcm.py" "$work/he1_mono_ref.pcm" "$work/he1_mono$period.pcm" 1 70 >/dev/null \
      && ok "HE-AAC v1 downmix to mono${period:+ switched every $period frames} matches $mix_ref (L + R) / 2 (worst block >= 70 dB)" \
      || bad "HE-AAC v1 downmix to mono${period:+ switched every $period frames} matches $mix_ref (L + R) / 2 (worst block >= 70 dB)"
  done
  case " ${EXTRA_CFLAGS:-} " in
    *" -DHELIX_FEATURE_AUDIO_CODEC_AAC_PS "*)
      "$he_aac" v2 44100 32000 "$work/he_in.pcm" "$work/he2.aac"
      ffmpeg -v error -y -i "$work/he2.aac" -f s16le -ac 2 -ar 44100 "$work/he2_ref.pcm"
      "$work/decode_file" aac 1024 "$work/he2.aac" "$work/he2.pcm" >/dev/null
      for c in 0 1; do
        python3 -I "$here/compare_pcm.py" "$work/he2_ref.pcm" "$work/he2.pcm" 2 70 --channel $c >/dev/null \
          && ok "HE-AAC v2 (parametric stereo) 32k channel $c decodes correctly vs ffmpeg (worst block >= 70 dB)" \
          || bad "HE-AAC v2 (parametric stereo) 32k channel $c decodes correctly vs ffmpeg (worst block >= 70 dB)"
      done
      ;;
  esac
else
  note "HE-AAC not checked (needs libfdk-aac)"
fi

# end of stream: flush() decodes the last frame (it appends an end marker)
ref_n=$(stat -c %s "$work/ref_whole.pcm"); s_n=$(stat -c %s "$work/s_1024.pcm")
if [ "$ref_n" -eq "$s_n" ]; then ok "AAC end of stream: last frame decoded"
else bad "AAC end of stream: $(( (ref_n - s_n) / 4 )) samples per channel missing"; fi
mp3_ref_n=$(stat -c %s "$work/mp3_320_ref.pcm"); mp3_n=$(stat -c %s "$work/mp3.pcm")
# ffmpeg trims the LAME encoder delay (gapless), helix does not: the output may be longer
if [ "$mp3_n" -ge "$mp3_ref_n" ]; then ok "MP3 end of stream: last frame decoded"
else bad "MP3 end of stream: $(( (mp3_ref_n - mp3_n) / 4 )) samples per channel missing"; fi

# a stream cut short inside its last frame must not decode that partial frame
# (the end marker of flush() must not count as frame data)
for n in 1 3; do
  head -c -$n "$work/issue44.aac" > "$work/cut$n.aac"
  "$work/decode_file" aac 1024 "$work/cut$n.aac" "$work/cut${n}_s.pcm" >/dev/null
  "$work/decode_file" aac whole "$work/cut$n.aac" "$work/cut${n}_w.pcm" >/dev/null
  cmp -s "$work/cut${n}_s.pcm" "$work/cut${n}_w.pcm" && ok "AAC stream cut by $n byte(s): partial last frame not decoded" \
    || bad "AAC stream cut by $n byte(s): partial last frame not decoded"
  head -c -$n "$work/mp3_320.mp3" > "$work/mcut$n.mp3"
  "$work/decode_file" mp3 1024 "$work/mcut$n.mp3" "$work/mcut${n}.pcm" >/dev/null
  # one MPEG frame less than the complete stream: 1152 samples x 2 channels x 2 bytes
  [ $(( $(stat -c %s "$work/mp3.pcm") - $(stat -c %s "$work/mcut${n}.pcm") )) -eq 4608 ] \
    && ok "MP3 stream cut by $n byte(s): partial last frame not decoded" \
    || bad "MP3 stream cut by $n byte(s): partial last frame not decoded"
done

# reporter's partial-frame file (issue #44), if provided
if [ -n "${REPORTER_AAC:-}" ] && [ -f "$REPORTER_AAC" ]; then
  "$work/decode_file" aac whole "$REPORTER_AAC" "$work/r_whole.pcm" >/dev/null
  "$work/decode_file" aac 1024 "$REPORTER_AAC" "$work/r_1024.pcm" >/dev/null
  python3 -I "$here/compare_pcm.py" "$work/r_whole.pcm" "$work/r_1024.pcm" 2 0 --identical-prefix >/dev/null \
    && ok "issue #44 file: 1024-byte writes == whole-frame decode" || bad "issue #44 file: 1024-byte writes == whole-frame decode"
else
  note "issue #44 file not given (set REPORTER_AAC to run it)"
fi

# audio-tools wrappers: the real AAC and MP3 decoders of arduino-audio-tools,
# linked with the emulator from its tests-cmake build (run that build once)
at_emu="${AUDIO_TOOLS_DIR:-}/tests-cmake/build/arduino-audio-tools/emulator/libarduino_emulator.a"
at_core="${AUDIO_TOOLS_DIR:-}/tests-cmake/build/_deps/arduino_emulator-src"
if [ -n "${AUDIO_TOOLS_DIR:-}" ] && [ -f "$at_emu" ]; then
  g++ $CXXFLAGS -DARDUINO -DIS_DESKTOP -I"$AUDIO_TOOLS_DIR/src" -I"$at_core/ArduinoCore-Linux/cores/arduino" \
    -I"$at_core/ArduinoCore-API" -I"$at_core/ArduinoCore-API/api" \
    -c "$here/audio_tools_wrapper.cpp" -o "$work/atw.o" \
    && g++ $CXXFLAGS "$work/atw.o" "$work"/aac/*.o "$work/mem.o" "$work"/mp3/*.o "$at_emu" -lpthread -o "$work/audio_tools_wrapper" \
    || { bad "audio-tools wrappers build"; echo "---- $pass passed, $fail failed, $known known issues"; exit 1; }
  # the wrapper test takes its parameters from the environment (see audio_tools_wrapper.cpp)
  at() { AT_CODEC=$1 AT_MODE=$2 AT_IN=$3 AT_OUT=$4 "$work/audio_tools_wrapper"; }
  at aac whole "$work/issue44.aac" "$work/at_aac_whole.pcm" > "$work/at_aac.txt"
  cmp -s "$work/at_aac_whole.pcm" "$work/ref_whole.pcm" && ok "audio-tools AAC write(all) == whole-frame decode" || bad "audio-tools AAC write(all) == whole-frame decode"
  at aac 1024 "$work/issue44.aac" "$work/at_aac_1024.pcm" >/dev/null \
    && cmp -s "$work/at_aac_1024.pcm" "$work/ref_whole.pcm" && ok "audio-tools AAC write(1024) == whole-frame decode" || bad "audio-tools AAC write(1024) == whole-frame decode"
  grep -q 'sample rate 44100' "$work/at_aac.txt" && ok "audio-tools AAC reports 44100 Hz" || bad "audio-tools AAC reports 44100 Hz"
  at mp3 1024 "$work/mp3_320.mp3" "$work/at_mp3.pcm" >/dev/null \
    && cmp -s "$work/at_mp3.pcm" "$work/mp3.pcm" && ok "audio-tools MP3 write(1024) == libhelix MP3 output" || bad "audio-tools MP3 write(1024) == libhelix MP3 output"
  AT_CODEC=aac AT_MODE=inactive AT_IN="$work/issue44.aac" AT_OUT="$work/at_inactive.pcm" timeout 30 "$work/audio_tools_wrapper" >/dev/null \
    && ok "audio-tools write() before begin()/after end() returns 0" || bad "audio-tools write() before begin()/after end() returns 0"
else
  note "audio-tools wrappers not checked (set AUDIO_TOOLS_DIR, build its tests-cmake once)"
fi

echo "---- $pass passed, $fail failed, $known known issues"
[ "$fail" -eq 0 ]
