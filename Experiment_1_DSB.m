clc; 
clear; 
close all;
[data, fs] = audioread("eric.wav");%fs:sample rate
%procedure 1:spectrum of audio signal
t = linspace(0,length(data)-1,length(data)).'/fs; %build time for every sec 
figure
plot(t, data')
xlabel('Time (s)'); ylabel('Amplitude');
title('Signal in time domain'); grid on
a=fft(data);
spectrum_unmodulated=fftshift(a);
F=linspace(-fs/2,fs/2,length(data));
figure
plot(F/1e3, abs(spectrum_unmodulated)/length(data))
xlabel('Frequency (kHz)'); ylabel('|X(f)|');
title('Magnitude spectrum'); grid on
ph = angle(spectrum_unmodulated);
ph(abs(spectrum_unmodulated) < 1e-3*max(abs(spectrum_unmodulated))) = 0;
figure
plot(F/1e3, ph)
xlabel('Frequency (kHz)'); ylabel('Phase (rad)');
title('Phase spectrum'); grid on

%procedure 2:LPF
f_lpf = 4000;
H  = double(abs(F) <= f_lpf).';  
%abs(F) <= 4000 is true (1) for frequencies between −4 and +4 kHz and false (0) elsewhere
figure
plot(F/1e3, H, 'LineWidth', 2); grid on
%ylim([-0.1 1.1]); xlim([-fs/2 fs/2]/1e3)
xlabel('Frequency (kHz)'); ylabel('H(f)')
title('Ideal low-pass filter, f_c = 4 kHz')

%procedure 3:obtain signal in time and freq domain
%freq domain
filtered_spectrum = spectrum_unmodulated .* H;
figure
plot(F/1e3, abs(filtered_spectrum)/length(data)); grid on
xlabel('Frequency (kHz)'); ylabel('|X_f(f)|');
title('Spectrum after filtering')
%time domain
filtered_signal = real(ifft(ifftshift(filtered_spectrum)));
%real removes tiny imaginary parts
figure
plot(t, filtered_signal)
xlabel('Time (s)'); ylabel('Amplitude');
title('Signal in time domain after filtering'); grid on



%procedure 4: sound the filtered audio
% sound(filtered_signal, fs);
% audiowrite("eric_lpf_4k.wav", filtered_signal, fs);

%procedure 5:1)DSB-TC
fc=100000;
fs2 = 5*fc;
%new sampling rate
Ac = 1;                             % carrier amplitude
mu = 0.5;    % modulation index 
Sm  = resample(filtered_signal, fs2/1000, fs/1000);% ratio 500/48 = 125/12 
N2  = length(Sm);
t2 = linspace(0, N2-1, N2).'/fs2;
%new time
F2 = linspace(-fs2/2, fs2/2, N2).';
%new freq
mn  = Sm / max(abs(Sm));              % normalize message to peak = 1
carrier = Ac*cos(2*pi*fc*t2);
dsb_tc_modulated_signal = Ac*(1 + mu*mn) .* carrier;
%time domain
figure
plot(t2, dsb_tc_modulated_signal);xlim([1 1.001]); grid on

xlabel('Time (s)'); ylabel('Amplitude');
title('DSB-TC signal')


%freq domain
dsb_tc_spectrum = fftshift(fft(dsb_tc_modulated_signal));
figure
plot(F2/1e3, abs(dsb_tc_spectrum)/N2);  xlim([-110 110]);grid on
xlabel('Frequency (kHz)'); ylabel('|S(f)|');
title('Spectrum of DSB-TC signal')


%procedure 5:2)DSB-SC
dsb_sc_modulated_signal=Sm.*carrier;
%time domain
figure
plot(t2, dsb_sc_modulated_signal); xlim([1 1.001]);grid on
xlabel('Time (s)'); ylabel('Amplitude');
title('DSB-SC signal')



%freq domain
dsb_sc_spectrum = fftshift(fft(dsb_sc_modulated_signal));
figure
plot(F2/1e3, abs(dsb_sc_spectrum)/N2); xlim([-110 110]); grid on
xlabel('Frequency (kHz)'); ylabel('|S(f)|');
title('Spectrum of DSB-SC signal')


%% Procedure 6: Envelope Detection

envelope_dsp_sc = abs(hilbert(dsb_sc_modulated_signal));
envelope_dsp_tc = abs(hilbert(dsb_tc_modulated_signal));

% Recover DSB-TC message
recovered_dsb_tc_message = (envelope_dsp_tc/Ac - 1)/mu;

% DSB-SC envelope detection (comparison only)
% It does not recover the original message because
% it loses the negative values.
recovered_dsb_sc_message = envelope_dsp_sc;

% Resampling
recovered_dsb_tc_message_resampled = resample(recovered_dsb_tc_message, fs, fs2);
recovered_dsb_sc_message_resampled = resample(recovered_dsb_sc_message, fs, fs2);

% Time vectors
t_tc = linspace(0,length(recovered_dsb_tc_message_resampled)-1,length(recovered_dsb_tc_message_resampled)).'/fs;
t_sc = linspace(0,length(recovered_dsb_sc_message_resampled)-1,length(recovered_dsb_sc_message_resampled)).'/fs;

% Play recovered signals
sound(recovered_dsb_tc_message_resampled, fs);
pause(length(recovered_dsb_tc_message_resampled)/fs + 1);

sound(recovered_dsb_sc_message_resampled, fs);

% Plot DSB-TC recovered signal
figure
plot(t_tc, recovered_dsb_tc_message_resampled);
xlabel('Time (s)');
ylabel('Amplitude');
title('Recovered DSB-TC Signal using Envelope Detection');
grid on

% Plot DSB-SC envelope
figure
plot(t_sc, recovered_dsb_sc_message_resampled);
xlabel('Time (s)');
ylabel('Amplitude');
title('DSB-SC Envelope Detection');
grid on


%% Procedure 7: Coherent Detection (DSB-SC)


dsb_coherent=carrier.*dsb_sc_modulated_signal;

f_lpf = 4000;
H2 = double(abs(F2) <= f_lpf);


coherent_spectrum = fftshift(fft(dsb_coherent));
filtered_coherent_spectrum = coherent_spectrum.*H2;

filtered_dsp_coherent = real(ifft(ifftshift(filtered_coherent_spectrum)));

recovered_message = 2*filtered_dsp_coherent;
recovered_message_resampled = resample(recovered_message, fs, fs2);
recovered_spectrum = fftshift(fft(recovered_message));
t_rec = (0:length(recovered_message_resampled)-1)'/fs;

figure
plot(t_rec, recovered_message_resampled);
xlabel('Time (s)');
ylabel('Amplitude');
title('Recovered DSB-SC Message using Coherent Detection');
grid on

figure
plot(F2/1e3, abs(recovered_spectrum)/N2);
xlabel('Frequency (kHz)');
ylabel('|M(f)|');
title('Recovered DSB-SC Signal in Frequency Domain');
grid on



%% Procedure 8: Frequency Spectrum of Recovered Signals

SNR_values = [0 10 30];

for i = 1:length(SNR_values)

    current_SNR = SNR_values(i);

    noisy_signal = awgn(dsb_sc_modulated_signal, current_SNR, 'measured');

    dsb_coherent = 2*carrier.*noisy_signal;

    coherent_spectrum = fftshift(fft(dsb_coherent));

    filtered_coherent_spectrum = coherent_spectrum.*H2;

    recovered_message = real(ifft(ifftshift(filtered_coherent_spectrum)));

    recovered_spectrum = fftshift(fft(recovered_message));

    figure
    plot(F2/1e3, abs(recovered_spectrum)/N2);
    xlabel('Frequency (kHz)');
    ylabel('|M(f)|');
    title(['Recovered DSB-SC Spectrum - SNR = ', num2str(current_SNR), ' dB']);
    grid on

end


%% Procedure 9: Coherent Detection with Frequency Error

Fc_error = 100.1e3;

% Receiver carrier with frequency error
received_carrier = cos(2*pi*Fc_error*t2);

% Coherent mixing
mixed_signal = 2*dsb_sc_modulated_signal.*received_carrier;

% Frequency domain
RX = fftshift(fft(mixed_signal));

% Apply LPF (4 kHz)
H_rx = double(abs(F2) <= 4000);

RX_filtered = RX.*H_rx;

% Back to time domain
rx_frequency_error = real(ifft(ifftshift(RX_filtered)));

% Plot first 10 ms
idx = 1:min(length(t2), round(0.01*fs2));

figure;
plot(t2(idx), rx_frequency_error(idx));
xlabel('Time (s)');
ylabel('Amplitude');
title('Coherent Detection with Frequency Error');
grid on;


%% Procedure 10: Coherent Detection with Phase Error

phase_error = deg2rad(20);

% Receiver carrier with phase error
received_carrier = cos(2*pi*fc*t2 + phase_error);

% Coherent mixing
mixed_signal = 2*dsb_sc_modulated_signal.*received_carrier;

% Frequency domain
RX = fftshift(fft(mixed_signal));

% Apply LPF (4 kHz)
H_rx = double(abs(F2) <= 4000);

RX_filtered = RX.*H_rx;

% Back to time domain
rx_phase_error = real(ifft(ifftshift(RX_filtered)));

% Plot first 10 ms
figure;
plot(t2(idx), rx_phase_error(idx));
xlabel('Time (s)');
ylabel('Amplitude');
title('Coherent Detection with Phase Error');
grid on;


%% Save All Figures

output_folder = fullfile(getenv('USERPROFILE'), 'Desktop', 'Results');

if ~exist(output_folder, 'dir')
    mkdir(output_folder);
end

figHandles = findall(0, 'Type', 'figure');

[~, order] = sort([figHandles.Number]);
figHandles = figHandles(order);

for k = 1:length(figHandles)

    filename = fullfile(output_folder, ...
        sprintf('Figure_%02d.png', k));

    exportgraphics(figHandles(k), filename);

end

disp(['All figures saved in: ', output_folder]);;