% Appendix 5: check that sim_vs_real.m uses the same signals as the Simulink model
clear; close all

sig  = 'burst';          % 'burst' (signal A) or 'mseq' (signal D)
tag  = [0.25 0.75];      % transmitter position (m)
beac = 1;                % beacon to compare

% ---- same settings as sim_vs_real.m ----
P = ips_default_params();
P.Q_tx   = 65;
P.fs_adc = 500e3;  fs = P.fs_adc;  Nrec = 4000;
P.h  = 1.037;
P.B  = [0.043 0.079; 1.003 0.018; 0.020 0.985; 0.972 0.964];
P.T_air = 22;  c = 331.3 + 0.606*P.T_air;
P.refl_on = false;  P.block_on = false;
P.engine = 'simulink';

% ---- 1) the Simulink model ----
mdl = 'ips_ultrasound_model';
if ~bdIsLoaded(mdl)
    if exist([mdl '.slx'], 'file'), load_system(mdl); else, build_ips_model(); end
end
set_param(mdl, 'FastRestart', 'off');
F  = ips_filters(P);
tx = ips_make_waveform(sig, P);  P.tx_dur = numel(tx)/P.fsim;
[rx, S] = ips_run_once(P, F, tx, tag, 1, false);          % noise off
LSB = P.Vref/2^P.nbits;
xs = (rx(:, beac) - P.Vbias)/LSB;                         % Simulink record in ADC counts
xs = [xs; zeros(max(0, Nrec - numel(xs)), 1)];  xs = xs(1:Nrec);

% ---- 2) the same record with the blocks of sim_vs_real.m ----
w  = filter(F.bB, F.aB, filter(F.bT, F.aT, [tx; zeros(round(9e-3*P.fsim), 1)]));
d  = S.d(beac);
n  = round(d/S.c*P.fsim);
y  = [zeros(n, 1); w];  y = y(1:round(P.fsim/fs):end);
xm = zeros(Nrec, 1);  m = min(Nrec, numel(y));  xm(1:m) = y(1:m);

% ---- compare ----
g  = max(abs(xs))/max(abs(xm));                            % same peak (the gain is set from the measurement in sim_vs_real)
xm = g*xm;
ts = arr_m6(round(xs) + 2048, fs);  tm = arr_m6(round(xm) + 2048, fs);
k  = abs(xs) > 0.05*max(abs(xs));                          % where the signal is
dev = 100*sqrt(mean((xs(k) - xm(k)).^2))/max(abs(xs));
fprintf('\nSignal %s, transmitter (%.2f, %.2f), beacon %d, distance %.3f m\n', sig, tag, beac, d);
fprintf('Arrival found by M6: Simulink %.4f ms, sim_vs_real %.4f ms\n', 1e3*ts, 1e3*tm);
fprintf('Difference in distance: %.2f mm\n', 1e3*c*(tm - ts));
fprintf('Difference in signal shape: %.1f %% of the peak (RMS, quantization of the 12-bit ADC included)\n', dev);

t = (0:Nrec-1)/fs*1e3;
f = figure('Color', 'w', 'Position', [80 80 800 360]); hold on; grid on; box on
plot(t, xs, 'k-', 'LineWidth', 1.2);
plot(t, xm, 'r--', 'LineWidth', 1.0);
xlim([1e3*ts - 0.3, 1e3*ts + 1.5]);
xlabel('time (ms)'); ylabel('ADC (counts)');
legend({'Simulink model (.slx)', 'same blocks in sim\_vs\_real.m'}, 'Location', 'northeast');
title(sprintf('Same received signal: arrival difference %.2f mm, shape difference %.1f %%', ...
      1e3*c*(tm - ts), dev), 'FontWeight', 'normal');
exportgraphics(f, 'fig_check_sim_vs_slx.png', 'Resolution', 300);
fprintf('Saved fig_check_sim_vs_slx.png\n');

function t = arr_m6(x, fs)     % M6, same as sim_vs_real.m and analyse_room.m
  x = double(x(:)); n = numel(x); L = round(0.6e-3*fs); m = (0:L-1)';
  tp = sin(2*pi*40e3*m/fs) .* (0.5 - 0.5*cos(2*pi*m/(L-1))); tp = tp/norm(tp);
  h = zeros(n,1); h(1) = 1; h(2:n/2) = 2; h(n/2+1) = 1;
  i1 = round(0.4e-3*fs); i2 = round(2.0e-3*fs);
  y = x - mean(x(i1:i2));
  env = abs(ifft(fft(filter(flipud(tp), 1, y)).*h));
  nzw = env(i1+L:i2); thr = mean(nzw) + 8*std(nzw) + eps; t = NaN; j = i2;
  while j < n
    jj = find(env(j:end) > thr, 1); if isempty(jj), return; end
    j = j + jj - 1; k = j;
    while k < n && env(k+1) >= env(k), k = k + 1; end
    if env(k) > 1.3*thr
      j50 = find(env(1:k) < 0.5*env(k), 1, 'last') + 1;
      if isempty(j50) || j50 < 2, j50 = max(j, 2); end
      e0 = env(j50-1); e1 = env(j50);
      t = ((j50 - 1) + (0.5*env(k) - e0)/max(e1 - e0, eps))/fs;
      return
    end
    j = k + L;
  end
end
