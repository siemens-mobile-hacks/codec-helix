# A MP3 and AAC Decoder using Helix

[![Arduino Library](https://img.shields.io/badge/Arduino-Library-blue.svg)](https://www.arduino.cc/reference/en/libraries/)
[![Zephyr Library](https://img.shields.io/badge/Zephyr-Library-blue.svg)](https://github.com/pschatzmann/codec-helix)
[![IDF Component](https://img.shields.io/badge/IDF-Component-blue.svg)](https://github.com/pschatzmann/codec-helix)
[![CMake](https://img.shields.io/badge/CMake-Supported-blue.svg)](https://cmake.org/)

I am providing the [Helix MP3 decoder from RealNetworks](https://en.wikipedia.org/wiki/Helix_Universal_Server) as a simple Arduino Library. The Helix decoders are based on 16bits integers, so they are a perfect fit to be used in Microcontrollers.

MP3 is a compressed audio file formats based on PCM. A 2.6 MB wav file can be compressed down to 476 kB MP3.

This project can be used stand alone or together with the [arduino-audio_tools library](https://github.com/pschatzmann/arduino-audio-tools). It can also be used from non Arduino based systems with the help of cmake.

The Helix MP3 decoder provides Layer 3 support for MPEG-1, MPEG-2, and MPEG-2.5. It supports variable bit rates, constant bit rates, and stereo and mono audio formats. 

## API Example

The API provides the decoded data to a __Arduino Stream__ or alternatively to a callback function. The platform dependent I2S implementations usually implement I2S as subclass of Stream, so you can just provide the corresponding I2S object to the constructor.

Here is a MP3 example using the callback:

```
#include "MP3DecoderHelix.h"
#include "music_mp3.h"

using namespace libhelix;

void dataCallback(MP3FrameInfo &info, int16_t *pcm_buffer, size_t len, void*) {
    for (int i=0; i<len; i+=info.nChans){
        for (int j=0;j<info.nChans;j++){
            Serial.print(pcm_buffer[i+j]);
            Serial.print(" ");
        }
        Serial.println();
    }
}

MP3DecoderHelix mp3(dataCallback);

void setup() {
    Serial.begin(115200);
    mp3.begin();
}

void loop() {
    Serial.println("writing...");
    mp3.write(music_data, music_len);    

    // restart from the beginning
    delay(2000);
    mp3.begin();
}

```

## Installation

For Arduino, you can download the library as zip and call include Library -> zip library. Or you can git clone this project into the Arduino libraries folder e.g. with

```
cd  ~/Documents/Arduino/libraries
git clone https://github.com/pschatzmann/codec-helix.git
```

This project can also be built and executed on your desktop with cmake:

```
cd codec-helix
mkdir build
cd build
cmake ..
make
```

## Parameters

The decoder needs to allocate a buffer to store a frame and the decoded data. The following default values have been defined in ConfigHelix.h: 

```
#define MP3_MAX_OUTPUT_SIZE 1024 * 5
#define MP3_MAX_FRAME_SIZE 1024 * 2 
#define AAC_MAX_OUTPUT_SIZE 1024 * 8 
#define AAC_MAX_FRAME_SIZE 2100 
```

These values are working with standard bitrates, but in some exceptional cases (with extreme (220kbs) or insane (320kbs) bitrates) you might need to increase these values e.g. to
```
#define MP3_MAX_OUTPUT_SIZE 1024 * 10
#define MP3_MAX_FRAME_SIZE 3200
```

Alternatively you can set the values in your sketch by calling the following methods:
```
setMaxPCMSize(int size)
setMaxFrameSize(int size)
```

## Decoder Options

These are compile-time definitions for the C decoders (CMake: the options in brackets). All are off by default; without them the decoders produce the same output as before. `HELIX_AAC_16BIT_COEFS` and `HELIX_MP3_16BIT_COEFS` trade accuracy for speed, `HELIX_AAC_SBR_LP` selects the low power SBR tool.

| Definition | CMake option | Effect |
|---|---|---|
| `HELIX_FEATURE_AUDIO_CODEC_AAC_PS` | `HELIX_AAC_PS` | HE-AAC v2: baseline parametric stereo (ISO/IEC 14496-3 8.6.4), stereo output from a mono SBR stream. About 13 KB more decoder state. |
| `HELIX_AAC_ARMV5E` | `HELIX_AAC_ARMV5E` | SBR QMF and FFT with 32x16 multiplies (`smulw*`) and 16-bit tables; on other targets the same arithmetic in C. |
| `HELIX_AAC_ARM_ASM` | `HELIX_AAC_ARM_ASM` | Assembly QMF analysis and synthesis convolutions, the gain slots of high-quality SBR, the PS decorrelator, hybrid filter and transient detector, the radix-4 FFT passes, the 32-point SBR FFT, the IMDCT twiddle rotations and the 16-bit PCM output for ARMv5TE and later in ARM state; needs `HELIX_AAC_ARMV5E` and `ARM`. |
| `HELIX_AAC_16BIT_COEFS` | `HELIX_AAC_16BIT_COEFS` | AAC FFT twiddles, DCT4 pre- and post-multiplication coefficients and synthesis windows as 16-bit coefficients with `smulw*`. Changes the output: on an AAC-LC stream the error against the ffmpeg floating point decoder grows from 0.26 to 0.46 LSB RMS and from 1 to 3 LSB at most. |
| `HELIX_AAC_SBR_LP` | `HELIX_AAC_SBR_LP` | Low power (real-valued) SBR for channel pairs, as the 3GPP TS 26.410 reference decoder does for stereo; single channels and parametric stereo keep high quality SBR. Changes the output of stereo HE-AAC v1 above the SBR crossover: on a test stream it stays within 1.1 LSB RMS of the 3GPP reference output. |
| `HELIX_AAC_HUFF_LUT` | `HELIX_AAC_HUFF_LUT` | AAC spectral Huffman codewords up to 8 bits decoded with one table lookup (11 KB of tables), the same output. |
| `HELIX_MP3_ARM_ASM` | `HELIX_MP3_ARM_ASM` | MP3 polyphase filter in ARM assembly instead of `polyphase.c`, and the 32-point DCT of the synthesis filter bank and the common long block IMDCT in ARM assembly; the same output. |
| `HELIX_MP3_16BIT_COEFS` | `HELIX_MP3_16BIT_COEFS` | MP3 polyphase filter with 16-bit coefficients and 32-bit sums (`smlaw*` in the assembly). Changes the output: on a 128 kbit/s stream the error against the ffmpeg floating point decoder grows from 0.24 to 0.44 LSB RMS and from 1 to 2 LSB at most. |
| `HELIX_MP3_DSP` | `HELIX_MP3_DSP` | `MP3SetDsp()`: dequantization and synthesis of MP3 granules on another processor, see [Offload to a DSP](#offload-to-a-dsp). |
| `HELIX_AAC_DSP` | `HELIX_AAC_DSP` | `AACSetDsp()`: AAC dequantization, inverse transform, low power SBR and parametric stereo on another processor, see [Offload to a DSP](#offload-to-a-dsp). |

`ARM` selects the ARM gcc code of `assembly.h` in both decoders (ARMv5TE: `clz`, `smull`, `smlal`).

Run-time controls:

- `AACSetPSEnable(decoder, enable)`: with PS support, turns parametric stereo on (stereo output) or off (mono output, no PS work), for example when a mono speaker replaces stereo headphones. `AACGetLastFrameInfo()` reports the channel count of the output.
- `MP3SetDownmix(decoder, downmix)`: decodes stereo streams into mono `(L + R) / 2` with half the synthesis work.
- `AACSetDownmix(decoder, downmix)`: decodes stereo streams into mono `(L + R) / 2`: AAC-LC with one inverse transform instead of two when the channels share their window (on an ARM926 about 28 % less work), HE-AAC with one SBR synthesis filter bank (about 12 %). The mono output equals the mean of the stereo output, also when switched during playback. Needs SBR support; SBR streams use a 16 KB buffer, allocated on the first call.

On an ARM926 (ARMv5TE) the ARM options take an HE-AAC v2 stream from about 43 to 35 million cycles per second of audio, and HE-AAC v1 from about 51 to 40.
On an ARM926, with the ARM options, AAC-LC 128 kbit/s stereo takes about 15.7 million cycles per second of audio, 14.7 with `HELIX_AAC_HUFF_LUT` and 13.6 with `HELIX_AAC_16BIT_COEFS` as well.
Stereo HE-AAC v1 takes about 37.1 million cycles per second, 30.7 with `HELIX_AAC_SBR_LP` and `HELIX_AAC_HUFF_LUT`, and 30.2 with `HELIX_AAC_16BIT_COEFS` as well.
Measured on a PMB8875 (ARM926EJ-S at 104 MHz, 8 KB instruction and data caches, code and data in SDRAM) with all options, MP3 128 kbit/s stereo takes about 27 million cycles per second, AAC-LC 128 kbit/s stereo 26 and stereo HE-AAC v1 65: twice the counts above, mostly from cache misses and multi-cycle instructions.
The tables of the ARMv5E paths are generated by the scripts in `tools/`.

The desktop tests run the decoder suite once more with `HELIX_FEATURE_AUDIO_CODEC_AAC_PS` and `HELIX_AAC_ARMV5E` (`host_suite_ps`), and with `HELIX_AAC_SBR_LP`, `HELIX_AAC_16BIT_COEFS`, `HELIX_AAC_ARMV5E`, `HELIX_MP3_16BIT_COEFS`, `HELIX_MP3_DSP` and `HELIX_AAC_DSP` (`host_suite_lp`); the HE-AAC inputs need libfdk-aac (`pkg-config fdk-aac`).

## Offload to a DSP

With `HELIX_MP3_DSP` and `HELIX_AAC_DSP` the decoders hand steps to a caller that runs them elsewhere, for example on the DSP of a phone.
The caller passes a table of operations and a context pointer; without a table, or when an operation refuses, the decoder does the step itself with the same output as without the option.

| Header | Set with | Steps |
|---|---|---|
| `libhelix-mp3/mp3dsp.h` | `MP3SetDsp(decoder, &ops, context)` | quantized values of a granule (`dequantize`), dequantized coefficients of a channel (`synthesize`) |
| `libhelix-aac/aacdsp.h` | `AACSetDsp(decoder, &ops, context)` | quantized long-block elements (`dequantize`), IMDCT, window and overlap of a channel (`transform`), low power SBR of channel pairs as a chain of jobs (`sbr*`), synthesis filter bank of mono elements with the decorrelator and mixing of parametric stereo (`qmf*`) |

A step taken by the caller leaves its PCM to the caller: `MP3Decode()` writes no PCM for a granule that went to `synthesize`, and `AACDecode()` none for a channel that went to `transform`.
The SBR jobs of a frame run while the decoder works on the next frame; `AACDspStep()` starts the next job when the caller's processor is idle, and `AACDspFinish()` completes the frame.
The headers describe the data of every step.

## Memory Management

On the ESP32 we support PSRAM: just activate it in the Arduino Tools menu and all the memory will be allocated in PSRAM.

## Logging

You can define the log level as Debug, Info, Warning, Error
```
LOGLEVEL_HELIX = LogLevelHelix::Info;
```

## Metadata

Try to avoid to send metadata to the decoder: in most cases the decoder can automatically ignore invalid mp3 segements, but in some cases it 
might not and crash. Use the [functionality of the AudioTools](https://github.com/pschatzmann/arduino-audio-tools/wiki/Audio-Metadata#metadata-and-decoders) to filter 
out the metadata


## Documentation

- [Desktop Tests](https://github.com/pschatzmann/codec-helix/blob/main/docs/DesktopTests.md): building and running the tests, sanitizers and fuzzing
- The [Class Documentation can be found here](https://pschatzmann.github.io/codec-helix/annotated.html)
- aac [readme.txt](https://github.com/pschatzmann/codec-helix/blob/main/src/libhelix-aac/readme.txt)
- mp3 [readme.txt](https://github.com/pschatzmann/codec-helix/blob/main/src/libhelix-mp3/readme.txt)
- I also suggest that you have a look at [my related blogs](https://www.pschatzmann.ch/home/tag/codecs/)

I recommend to use this library together with my [Arduino Audio Tools](https://github.com/pschatzmann/arduino-audio-tools). 
This is just one of many codecs that I have collected so far: Further details can be found in the [Encoding and Decoding Wiki](https://github.com/pschatzmann/arduino-audio-tools/wiki/Encoding-and-Decoding-of-Audio) of the Audio Tools.

### Final Comments

This library is based on a adapted version of libhelix from [Earle Phil Hower's ESP8288Audio library](https://github.com/earlephilhower/ESP8266Audio)  
The decoder code is from the Helix project and licensed under RealNetwork's [RPSL license](https://github.com/pschatzmann/codec-helix/blob/main/src/libhelix-mp3/RPSL.txt). For commercial use you might still going to need the usual AAC licensing.


