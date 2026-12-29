clc;
clear;
close all;

% step 1: read audio file and find spectrum

[x,Fs] = audioread('eric.wav');

if size(x,2) == 2
    x = mean(x,2);
end

N = length(x);
t = (0:N-1)'/Fs;

X = fft(x);
X_shifted = fftshift(X);

f = (-floor(N/2):ceil(N/2)-1)'*(Fs/N);

figure('Name','Audio Preprocessing');

subplot(2,2,1);
plot(t,x);
xlabel('Time (s)');
ylabel('Amplitude');
title('Original Audio Signal');
grid on;

subplot(2,2,2);
plot(f,abs(X_shifted)/N);
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('Original Audio Spectrum');
grid on;


% step 2: ideal LPF

W = 4000;

H = abs(f) <= W;

X_filtered_shifted = X_shifted .* H;
X_filtered = ifftshift(X_filtered_shifted);
x_filtered = real(ifft(X_filtered));


% step 3: filtered signal in time and frequency domains

subplot(2,2,3);
plot(t,x_filtered);
xlabel('Time (s)');
ylabel('Amplitude');
title('Filtered Signal');
grid on;

subplot(2,2,4);
plot(f,abs(X_filtered_shifted)/N);
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('Filtered Signal Spectrum (BW = 4 kHz)');
grid on;

sound(x_filtered,Fs);
pause(length(x_filtered)/Fs + 1);


% --- Experiment 2: Single Sideband Modulation ---


% step 4: DSB-SC modulation

Fc = 100e3;
Fs_new = 5*Fc;

x_resampled = resample(x_filtered,Fs_new,Fs);

% remove DC component
x_resampled = x_resampled - mean(x_resampled);

N_new = length(x_resampled);
t_new = (0:N_new-1)'/Fs_new;

carrier = cos(2*pi*Fc*t_new);

dsb_sc = x_resampled .* carrier;

S_sc = fftshift(fft(dsb_sc));

f_mod = (-floor(N_new/2):ceil(N_new/2)-1)'*(Fs_new/N_new);

figure('Name','DSB-SC and SSB-SC Modulation');

subplot(2,2,1);
plot(f_mod,abs(S_sc)/N_new);
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('DSB-SC Frequency Spectrum');
grid on;
xlim([-150e3 150e3]);


% step 5: SSB-SC modulation

% Keep the lower sideband and remove the upper sideband

H_ssb = (abs(f_mod) >= Fc-W) & (abs(f_mod) <= Fc);

S_ssb = S_sc .* H_ssb;

ssb_sc = real(ifft(ifftshift(S_ssb)));

subplot(2,2,2);
plot(f_mod,abs(S_ssb)/N_new);
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('SSB-SC Frequency Spectrum (LSB)');
grid on;
xlim([-150e3 150e3]);


% compare between DSB-SC and SSB-SC

subplot(2,2,3);
plot(f_mod,abs(S_sc)/N_new);
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('DSB-SC Spectrum');
xlim([95e3 105e3]);
grid on;

subplot(2,2,4);
plot(f_mod,abs(S_ssb)/N_new);
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('SSB-SC Spectrum');
xlim([95e3 105e3]);
grid on;


% step 6: coherent detection without noise

received_carrier = cos(2*pi*Fc*t_new);

mixed_signal = 4*ssb_sc.*received_carrier;

RX = fftshift(fft(mixed_signal));

H_rx = abs(f_mod) <= W;

RX_filtered = RX .* H_rx;

rx_coherent = real(ifft(ifftshift(RX_filtered)));


% received signal in time domain

figure('Name','Ideal Coherent Detection');

subplot(2,1,1);
plot(t_new,rx_coherent);
xlabel('Time (s)');
ylabel('Amplitude');
title('SSB-SC Recovered Signal');
grid on;


% received signal in frequency domain

subplot(2,1,2);
plot(f_mod,abs(RX_filtered)/N_new);
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('SSB-SC Recovered Spectrum');
xlim([-10e3 10e3]);
grid on;


% received audio

rx_audio = resample(rx_coherent,Fs,Fs_new);

disp('Playing recovered SSB-SC signal...');
sound(rx_audio,Fs);
pause(length(rx_audio)/Fs + 1);


% step 7: SSB-SC using 4th order butterworth Filter

Wn = Fc/(Fs_new/2);

[b,a] = butter(4,Wn,'low');

ssb_butter = filter(b,a,dsb_sc);

S_butter = fftshift(fft(ssb_butter));

figure('Name','Butterworth Filtration');

subplot(2,2,[1 2]);
plot(f_mod,abs(S_butter)/N_new);
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('SSB-SC Spectrum using Butterworth Filter');
xlim([-150e3 150e3]);
grid on;


% compare between ideal and butterworth

subplot(2,2,3);
plot(f_mod,abs(S_ssb)/N_new);
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('SSB-SC using Ideal Filter');
xlim([95e3 105e3]);
grid on;

subplot(2,2,4);
plot(f_mod,abs(S_butter)/N_new);
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('SSB-SC using Butterworth Filter');
xlim([95e3 105e3]);
grid on;


% coherent Detection using butterworth

mixed_butter = 4*ssb_butter.*received_carrier;

[b_rx,a_rx] = butter(4,W/(Fs_new/2),'low');

rx_butter = filter(b_rx,a_rx,mixed_butter);


% received signal in time domain

figure('Name','Butterworth Coherent Detection');

subplot(2,1,1);
plot(t_new,rx_butter);
xlabel('Time (s)');
ylabel('Amplitude');
title('Recovered Signal using Butterworth Filter');
grid on;


% received Signal in frequency Domain

RX_butter = fftshift(fft(rx_butter));

subplot(2,1,2);
plot(f_mod,abs(RX_butter)/N_new);
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('Recovered Spectrum using Butterworth Filter');
xlim([-10e3 10e3]);
grid on;


% received audio

rx_butter_audio = resample(rx_butter,Fs,Fs_new);

disp('Playing Butterworth recovered signal...');
sound(rx_butter_audio,Fs);
pause(length(rx_butter_audio)/Fs + 1);


% step 8: coherent detection with noise

SNR_values = [0 10 30];

noise_fig = figure('Name','Coherent Detection with Noise');

for k = 1:length(SNR_values)

    noisy_signal = awgn(ssb_sc,SNR_values(k),'measured');

    mixed_signal = 4*noisy_signal.*received_carrier;

    RX = fftshift(fft(mixed_signal));

    RX_filtered = RX .* H_rx;

    rx_noisy = real(ifft(ifftshift(RX_filtered)));


    % time Domain

    figure(noise_fig);

    subplot(3,2,2*k-1);
    plot(t_new,rx_noisy);
    xlabel('Time (s)');
    ylabel('Amplitude');
    title(['SSB Coherent Detection - SNR = ', ...
        num2str(SNR_values(k)),' dB']);
    grid on;


    % frequency Domain

    subplot(3,2,2*k);
    plot(f_mod,abs(RX_filtered)/N_new);
    xlabel('Frequency (Hz)');
    ylabel('Magnitude');
    title(['SSB Recovered Spectrum - SNR = ', ...
        num2str(SNR_values(k)),' dB']);
    xlim([-10e3 10e3]);
    grid on;


    % received Audio

    rx_audio = resample(rx_noisy,Fs,Fs_new);

    disp(['Playing recovered signal at SNR = ', ...
        num2str(SNR_values(k)),' dB']);

    sound(rx_audio,Fs);
    pause(length(rx_audio)/Fs + 1);

end


% step 9: SSB-TC modulation and envelope detection

A = 2*max(abs(x_resampled));

% add the carrier to the ideal SSB-SC signal

ssb_tc = ssb_sc + A*carrier;

S_tc = fftshift(fft(ssb_tc));


% SSB-TC in time domain

figure('Name','SSB-TC and Envelope Detection');

subplot(3,1,1);
plot(t_new,ssb_tc);
xlabel('Time (s)');
ylabel('Amplitude');
title('SSB-TC Modulated Signal');
grid on;


% SSB-TC in frequency domain

subplot(3,1,2);
plot(f_mod,abs(S_tc)/N_new);
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('SSB-TC Frequency Spectrum');
xlim([-150e3 150e3]);
grid on;


% envelope detection

env_tc = abs(hilbert(ssb_tc));

% remove DC bias and compensate for amplitude

rx_tc = 2*(env_tc - mean(env_tc));


% received signal in time domain

subplot(3,1,3);
plot(t_new,rx_tc);
xlabel('Time (s)');
ylabel('Amplitude');
title('SSB-TC Recovered Signal using Envelope Detector');
grid on;


% received audio

rx_tc_audio = resample(rx_tc,Fs,Fs_new);

disp('Playing SSB-TC envelope detected signal...');
sound(rx_tc_audio,Fs);
pause(length(rx_tc_audio)/Fs + 1);


% compare between detection methods

figure('Name','Comparison between Detection Methods');

subplot(4,1,1);
plot(t_new,x_resampled);
title('Original Filtered Message');
ylabel('Amplitude');
grid on;

subplot(4,1,2);
plot(t_new,rx_coherent);
title('SSB-SC Coherent Detection');
ylabel('Amplitude');
grid on;

subplot(4,1,3);
plot(t_new,rx_butter);
title('Butterworth Coherent Detection');
ylabel('Amplitude');
grid on;

subplot(4,1,4);
plot(t_new,rx_tc);
title('SSB-TC Envelope Detection');
xlabel('Time (s)');
ylabel('Amplitude');
grid on;
