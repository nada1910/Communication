# Analog Communications: Modulation & Demodulation

**Group 3, Section 2**

- Farah Ahmed
- Farah Elsaid
- Nada Hesham
- Amr Farouk
- Yehia Hussien
- Ali Mohamed

## Contents

- [Files and how to run](#files-and-how-to-run)
- [1. Preparing the message](#1-preparing-and-preprocessing-the-message)
- [2. Experiment 1: DSB](#2-experiment-1-double-sideband-modulation-dsb)
- [3. Experiment 2: SSB](#3-experiment-2-single-sideband-modulation-ssb)
- [4. Experiment 3: FM](#4-experiment-3-frequency-modulation-fm)
- [5. Overall conclusion](#5-overall-conclusion)

## Files and how to run

| File | Description |
|---|---|
| `Experiment_1_DSB.m` | DSB-TC and DSB-SC, envelope and coherent detection, noise and carrier errors |
| `Experiment_2_SSB.m` | SSB-SC and SSB-TC, ideal and Butterworth filtering, noise |
| `Experiment_3_FM.m` | NBFM and WBFM generation and demodulation |
| `eric.wav` | Message signal (mono, 48 kHz, about 8.6 s) |

**Requirements:** MATLAB with the Signal Processing Toolbox (`resample`, `hilbert`, `butter`). Experiments 1 and 2 also need the Communications Toolbox (`awgn`).

Place `eric.wav` in the same folder as the scripts and run one script at a time. The scripts play audio, so check your volume first. `Experiment_1_DSB.m` also saves its figures to `Desktop\Results` using the Windows `USERPROFILE` variable; change `output_folder` on macOS or Linux.

## 1. Preparing and Preprocessing the Message

The audio file `eric.wav` is loaded and plotted in the time and frequency domains (`fftshift` centres the spectrum at zero). An ideal low-pass filter is then applied in the frequency domain, and the inverse FFT gives the band-limited message:

**H(f) = 1 for |f| ≤ 4 kHz, and 0 otherwise**

The filtered audio sounds slightly duller because high-frequency detail is removed, but it remains understandable. It is the input to all three experiments.

![Original and filtered message](images/preprocessing.png)

## 2. Experiment 1: Double Sideband Modulation (DSB)

### 2.1 Introduction and aim

DSB multiplies the message by a high-frequency carrier, shifting its spectrum around the carrier and producing upper (USB) and lower (LSB) sidebands. DSB-TC transmits the carrier with the sidebands and allows envelope detection. DSB-SC suppresses the carrier and needs coherent detection. The aim is to generate both, study both detectors, and observe the effects of noise and carrier errors.

### 2.2 Sampling frequency

The carrier is Fc = 100 kHz. The message is resampled to Fs = 5Fc = 500 kHz.

### 2.3 Signal generation

- **DSB-TC:** s(t) = Ac [1 + μ mₙ(t)] cos(2πFct), with μ = 0.5 and mₙ(t) the message normalised to a peak of 1.
- **DSB-SC:** s(t) = m(t) cos(2πFct)

![DSB-TC and DSB-SC spectra](images/dsb_spectra.png)

### 2.4 Envelope detection

The envelope is `abs(hilbert(s))`. For DSB-TC it follows 1 + μmₙ(t), so removing the offset and dividing by μ recovers the message. For DSB-SC it is |m(t)|: negative parts become positive, so the message is not recovered correctly.

![Envelope detection](images/dsb_envelope.png)

### 2.5 Coherent detection of DSB-SC

The received signal is multiplied by a synchronised carrier, r(t) = 2s(t) cos(2πFct), and an ideal 4 kHz low-pass filter removes the component around 2Fc.

![Coherent detection](images/dsb_coherent.png)

#### Effect of noise

White Gaussian noise (AWGN) is added at SNR = 0, 10 and 30 dB. The recovered signal becomes cleaner as SNR increases.

![DSB-SC with noise](images/dsb_noise.png)

### 2.6 Frequency and phase errors

- **Frequency error:** the receiver uses 100.1 kHz. The output is m(t) cos(2π·100t), so its amplitude rises and falls (beating).
- **Phase error:** the receiver carrier is shifted by 20°. The output is m(t) cos 20° ≈ 0.94 m(t), a slight attenuation.

![Frequency and phase errors](images/dsb_errors.png)

### 2.7 Conclusion

DSB-TC can be recovered with an envelope detector, while DSB-SC needs coherent detection. Higher SNR improves recovery. A frequency mismatch causes beating, and a phase mismatch scales the output by cos φ.

## 3. Experiment 2: Single Sideband Modulation (SSB)

### 3.1 Generation of SSB-SC

The filtered message is resampled to 500 kHz and its DC component is removed. DSB-SC is generated first:

s(t) = m(t) cos(2πFct), S(f) = ½[M(f − Fc) + M(f + Fc)]

This gives an LSB from 96 to 100 kHz and a USB from 100 to 104 kHz. An ideal filter keeps only the LSB, reducing the bandwidth from 8 kHz to 4 kHz (50%) without losing message information.

![DSB-SC and SSB-SC spectra](images/ssb_spectra.png)

### 3.2 Coherent detection

The LSB signal is s(t) = ½[m(t) cos(2πFct) + mₕ(t) sin(2πFct)], where mₕ(t) is the Hilbert transform of m(t). It is multiplied by a synchronised carrier and passed through an ideal 4 kHz low-pass filter. The factor of 4 in the code restores the amplitude.

![SSB-SC coherent detection](images/ssb_coherent.png)

### 3.3 Practical Butterworth filter

The process is repeated with a 4th-order Butterworth low-pass filter at 100 kHz:

Wn = Fc / (Fs/2) = 100000 / 250000 = 0.4

Its transition is gradual, so it cannot remove the adjacent USB without affecting the LSB. Demodulation uses a second 4th-order Butterworth filter at 4 kHz. These filters introduce attenuation and phase shifts.

![Butterworth filtering](images/ssb_butterworth.png)

### 3.4 Effect of noise

AWGN is added to the ideal SSB-SC signal at 0, 10 and 30 dB, where SNR(dB) = 10 log₁₀(P_signal / P_noise). The low-pass filter removes out-of-band noise, but noise inside the message band remains. Recovery improves as SNR increases.

![SSB-SC with noise](images/ssb_noise.png)

### 3.5 SSB-TC and envelope detection

A carrier of amplitude A = 2 max|m(t)| is added to the SSB-SC signal. The envelope is:

env(t) = √[(A + m(t)/2)² + (mₕ(t)/2)²] ≈ A + m(t)/2

The mean is removed and the result is doubled. The approximation holds when the carrier is large, so some distortion remains.

![SSB-TC and envelope detection](images/ssb_tc.png)

### 3.6 Comparison of detection methods

| Method | Strength | Limitation |
|---|---|---|
| Coherent, ideal filter | Most accurate reconstruction | Needs carrier synchronisation; filter is not realisable |
| Coherent, Butterworth | Realisable filters | Amplitude and phase distortion; incomplete sideband suppression |
| SSB-TC, envelope | Simple receiver | Extra carrier power; some nonlinear distortion |

![Comparison of detection methods](images/ssb_comparison.png)

### 3.7 Conclusion

SSB halves the transmission bandwidth compared with DSB, at the cost of more demanding filtering and detection.

## 4. Experiment 3: Frequency Modulation (FM)

### 4.1 Generation of NBFM and WBFM

The filtered message is resampled to 500 kHz and normalised so that |m(t)| ≤ 1:

s(t) = cos(2πFct + 2πk_f ∫m(τ)dτ)

The integral is approximated by `cumsum(m)/Fs2`. The modulation index is β = k_f / W, with W = 4 kHz.

| Type | β | k_f | Carson bandwidth 2(β+1)W |
|---|---|---|---|
| NBFM | 0.1 | 400 Hz | 8.8 kHz |
| WBFM | 5 | 20 kHz | 48 kHz |

### 4.2 Spectrum observations

NBFM looks similar to AM: a strong carrier with two small sidebands. WBFM spreads its energy over many sidebands and needs much more bandwidth, which in theory buys better noise immunity (noise is not simulated in this experiment).

![NBFM and WBFM spectra](images/fm_spectra.png)

### 4.3 Narrowband condition

For β ≪ 1:

s(t) ≈ cos(2πFct) − [2πk_f ∫m(τ)dτ] sin(2πFct)

This resembles AM, except that the sideband term is 90° out of phase with the carrier, and the envelope stays almost constant.

### 4.4 Demodulation: differentiator and envelope detector

ds/dt = −2π[Fc + k_f m(t)] sin(2πFct + 2πk_f ∫m(τ)dτ)

Differentiation turns frequency variation into amplitude variation, giving env(t) = 2π[Fc + k_f m(t)]. Dividing by 2π, removing the mean and dividing by k_f recovers m(t).

![Recovered FM signals](images/fm_recovered.png)

![Recovered FM spectra](images/fm_recovered_spectra.png)

**Known issue:** the first sample of the differentiator output is set to zero, which creates a large spike at the start of the recovered signal (visible in the NBFM plot). Because playback is normalised to the peak, the recovered NBFM audio is very quiet.

### 4.5 Conclusion

The modulation index decides whether FM is narrowband or wideband. Differentiation followed by envelope detection recovers the message.

## 5. Overall Conclusion

DSB shows the difference between transmitting and suppressing the carrier. SSB saves bandwidth by sending one sideband, but practical filtering limits it. FM carries information in the instantaneous frequency, with WBFM using more bandwidth than NBFM. Together the experiments show the trade-offs between bandwidth, power, receiver complexity, synchronisation and signal quality.
