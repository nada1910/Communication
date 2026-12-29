clc;
clear;
close all;

% Step 1: Read file and find spectrum
[x,Fs] = audioread('eric.wav');

if size(x,2) == 2
    x = mean(x,2);              
end

N = length(x);

t = (0:N-1)'/Fs;


figure; 
plot(t,x); 
xlabel('Time (s)'); 
ylabel('Amplitude'); 
title('Original Audio Signal');
grid on;

X = fft(x);
X_shifted = fftshift(X);

f = (-floor(N/2):ceil(N/2)-1)' * (Fs/N);

figure; 
plot(f,abs(X_shifted)/N); 
xlabel('Frequency (Hz)'); 
ylabel('Magnitude');
title('Original Audio Spectrum');
grid on;


% Step 2: Ideal low-pass filter (BW = 4 kHz)
H = double(abs(f) <= 4000);
X_filtered_shifted = X_shifted .* H;
X_filtered = ifftshift(X_filtered_shifted);
x_filtered = real(ifft(X_filtered));

% Step 3: Filtered signal in time and frequency domains
figure; 
plot(t,x_filtered); 
xlabel('Time (s)'); 
ylabel('Amplitude'); 
title('Filtered Signal (Time Domain)');
grid on;

figure; 
plot(f,abs(X_filtered_shifted)/N);
xlabel('Frequency (Hz)'); 
ylabel('Magnitude');
title('Filtered Signal Spectrum (BW = 4 kHz)');
grid on;

% Step 4: Sound the signals 
disp('Playing original...');   sound(x,Fs);          pause(N/Fs + 0.5);
disp('Playing filtered...');   sound(x_filtered,Fs); pause(N/Fs + 0.5);

%%%% Experiement 3 %%%%

% Step 2: Generate NBFM / WBFM
Fc  = 100000;
Fs2 = 5*Fc;                                  
m   = resample(x_filtered, Fs2, Fs);  

m   = m / max(abs(m));                      
N2  = length(m);
t2  = (0:N2-1)'/Fs2;
W   = 4000;                                 

% kf = frequency sensitivity (Hz per unit amplitude)
beta_NB = 0.1;   
kf_NB = beta_NB * W;       
beta_WB = 5;     
kf_WB = beta_WB * W;       

% Integrate message and generate it 
int_m = cumsum(m) / Fs2;                     
s_NB = cos(2*pi*Fc*t2 + 2*pi*kf_NB*int_m);
s_WB = cos(2*pi*Fc*t2 + 2*pi*kf_WB*int_m);

% Message in frequency domian
f2 = (-floor(N2/2):ceil(N2/2)-1)' * (Fs2/N2);
s_nb = fft(s_NB);
S_NB = fftshift(s_nb)/N2;
s_wb = fft(s_WB);
S_WB = fftshift(s_wb)/N2;

figure;
subplot(2,1,1); 
plot(f2/1000,abs(S_NB)); 
xlim([0 200]);
xlabel('Frequency (kHz)'); 
ylabel('Magnitude');
title(['NBFM Spectrum, \beta = ' num2str(beta_NB)]);
grid on; 

subplot(2,1,2); 
plot(f2/1000,abs(S_WB));  
xlim([0 200]);
xlabel('Frequency (kHz)'); 
ylabel('Magnitude');
title(['WBFM Spectrum, \beta = ' num2str(beta_WB)]);
grid on;

% Carson's rule bandwidths
BW_NB = 2*(beta_NB+1)*W;
BW_WB = 2*(beta_WB+1)*W;
fprintf('Carson BW: NBFM = %.1f kHz, WBFM = %.1f kHz\n', BW_NB/1e3, BW_WB/1e3);

% Step 3: Demodulation using differentiator + envelope detector (no noise)
demod = @(s,kf) local_fm_demod(s,kf,Fs2);

m_NB = demod(s_NB,kf_NB);
m_WB = demod(s_WB,kf_WB);

% Back to the original sampling rate
m_NB_out = resample(m_NB, Fs, Fs2);
m_WB_out = resample(m_WB, Fs, Fs2);

figure;
subplot(3,1,1); 
plot(t2,m);     
xlim([0 t2(end)]); 
title('Original message (normalized)');
grid on;

subplot(3,1,2); 
plot(t2,m_NB);
xlim([0 t2(end)]); 
title('Recovered NBFM');
grid on;

subplot(3,1,3); 
plot(t2,m_WB);
xlim([0 t2(end)]); 
title('Recovered WBFM');
xlabel('Time (s)');
grid on;

disp('Playing recovered NBFM...'); sound(m_NB_out/max(abs(m_NB_out)),Fs); pause(length(m_NB_out)/Fs + 0.5);
disp('Playing recovered WBFM...'); sound(m_WB_out/max(abs(m_WB_out)),Fs); pause(length(m_WB_out)/Fs + 0.5);

% Spectrum of the recovered signals
M_NB = fftshift(fft(m_NB))/N2;  
M_WB = fftshift(fft(m_WB))/N2;

figure;
subplot(2,1,1); 
plot(f2/1000,abs(M_NB)); 
xlim([-10 10]); 
title('Recovered NBFM spectrum');
grid on;

subplot(2,1,2); 
plot(f2/1e3,abs(M_WB)); grid on; 
xlim([-10 10]); 
title('Recovered WBFM spectrum');
xlabel('Frequency (kHz)');
grid on;

% Local function 
function m_hat = local_fm_demod(s,kf,Fs2)
    d   = [0; diff(s)] * Fs2;
    env = abs(hilbert(d));               
    m_hat = (env/(2*pi) - mean(env/(2*pi))) / kf;   
end
