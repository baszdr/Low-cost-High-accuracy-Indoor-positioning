% Section 4.1.4: record one signal (a-d) on one beacon and plot it
port = "COM7";
sig  = 'd';          % 'a' burst, 'b' chirp, 'c' Barker-13, 'd' m-sequence
bcn  = '1';          % beacon '1'..'4'
fs   = 500e3;

clear s; delete(serialportfind)
s = serialport(port, 115200); s.Timeout = 5;
flush(s); write(s, sig, "char"); pause(0.05);
flush(s); write(s, bcn, "char");
h = read(s, 2, "uint16"); x = double(read(s, h(2), "uint16"));
clear s

y = x(:) - mean(x(300:1000));
tms = (0:numel(y)-1)'/fs*1e3;
i0 = find(abs(y(300:end)) > 40, 1) + 299;
if isempty(i0), disp('No burst received - transmitter on? under the beacon?'); return; end
fprintf('signal %s, beacon %s: peak %.0f counts, first arrival %.3f ms\n', ...
    sig, bcn, max(abs(y(300:end))), i0/fs*1e3);

figure('Name', ['Signal ' sig]);
subplot(2,1,1);
plot(tms, y); grid on; xlabel('time (ms)'); ylabel('ADC counts');
title(['Received signal ' upper(sig) ', beacon ' bcn]);
xlim([i0/fs*1e3 - 0.2, i0/fs*1e3 + 2.2]);

subplot(2,1,2);
seg = y(i0 : min(i0 + 1000, numel(y)));
w = 0.5 - 0.5*cos(2*pi*(0:numel(seg)-1)'/(numel(seg)-1));
Y = abs(fft(seg .* w, 8192));
f = (0:8191)'/8192*fs/1e3;
plot(f(1:4096), 20*log10(Y(1:4096)/max(Y))); grid on
xlim([20 60]); ylim([-40 0]); xlabel('frequency (kHz)'); ylabel('dB');
title('Spectrum of the received signal');