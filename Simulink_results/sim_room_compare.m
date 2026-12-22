% Section 4.11: Simulink model compared with the measurements
% Fig. 1 calibration offset of each beacon (model, lab grid S4, room S9)
% Fig. 2 1 x 1 m grid: position error of every point, model against measurement (S4)
% Fig. 3 room: position error of every point, model against measurement (S9)
clear; close all
cd(fileparts(mfilename('fullpath')));   % work in the folder of this script (model files and saved results)
ENGINE  = 'simulink';     % same records as sim_vs_real.m ('matlab' = same model as code, faster)
dataDir = fullfile(fileparts(mfilename('fullpath')), '..', 'ips_data');
roomDir = fullfile(dataDir, 'sec4_9_S9_room_20261207');        % room session S9
labDir  = fullfile(dataDir, 'sec4_2_S4_grid_ABCD_20261126');   % lab grid S4 (calibration captures)
gridCsv = fullfile(dataDir, 'results_ch4', 'all_points.csv');  % S4 errors of every point (make_results.m)
nMC     = 5;              % model runs with new noise (the error of every point is the RMS of the runs)
rng(4);
if ~isfile(fullfile(roomDir, 'S9_sigA_calib.mat')), error('Room data not found: check dataDir at the top'); end
if ~isfile(fullfile(labDir, 'S4_sigA_calib.mat')),  error('Lab data not found: check dataDir at the top'); end
if ~isfile(gridCsv), error('all_points.csv not found: check dataDir at the top'); end
outDir = 'results_sim_vs_real'; if ~exist(outDir, 'dir'), mkdir(outDir); end

% ---------------- hardware settings (same as sim_vs_real.m) ----------------
P = ips_default_params();
P.Q_tx = 65;
fs = 500e3; Nrec = 4000; temp = 22; c = 331.3 + 0.606*temp;
nBurst = 20; nCal = 50;
ampA_cal = 121;           % measured peak of signal A, beacon 1, grid centre (counts)
ampRoom  = 30;            % measured amplitude at the room centre (counts)
% lab 1 x 1 m grid: nominal corners, height 1.037 m
LAB.B = [0 0; 1 0; 0 1; 1 1]; LAB.z = 1.037;
[gx, gy] = meshgrid(0:0.25:1); LAB.pts = [gx(:) gy(:)]; LAB.P0 = [0.5 0.5];
LAB.noise = 2.3; LAB.gain = [127 139 35 157]/127;
Bfit = [0.043 0.079; 1.003 0.018; 0.020 0.985; 0.972 0.964];   % real lab beacon places (fit, Table 4.13), used for S4
% room: nominal square 2.5 x 2.5 m, transmitter on the table 0.775 m below the beacons
ROOM.B = [0 0; 2.5 0; 0 2.5; 2.5 2.5]; ROOM.z = 0.775;
ROOM.pts = [1.25 0.50; 0.50 0.50; 0.50 0.25; 0.50 2.00; 2.00 1.25; 1.25 0.25; 0.50 1.25; 2.00 2.00];
ROOM.P0 = [1.25 1.25]; ROOM.noise = 3.5;
% room measurement: tape geometry and heights (same as sec4_9_room_analysis.m)
Btape = [0.00 0.00; 2.52 0.00; -0.01 2.65; 2.67 2.60];
zTable = 0.775; P0 = [1.25 1.25];
fix = {'x125_y050_r2', [1.25 0.25];  'x020_y125', [2.00 1.25];  'x025_y250', NaN};

% ---------------- model records (noise-free) ----------------
P.fs_adc = fs; P.engine = ENGINE; P.refl_on = false; P.block_on = false;
if strcmpi(ENGINE, 'simulink')
    mdl = 'ips_ultrasound_model';
    if ~bdIsLoaded(mdl)
        if exist([mdl '.slx'], 'file'), load_system(mdl); else, build_ips_model(); end
    end
    set_param(mdl, 'FastRestart', 'off');
    P.fsim = 1e6;  P.maxDelay = round(30e-3*P.fsim);
end
F = ips_filters(P);
sigs = {'A', 'burst'; 'D', 'mseq'};
cacheVR = fullfile(outDir, ['model_records_' ENGINE '_nominal_nominal.mat']);   % made by sim_vs_real.m
cacheRm = fullfile(outDir, ['model_records_' ENGINE '_room.mat']);
if isfile(cacheRm), q = load(cacheRm); else, q = struct(); end
if isfile(cacheVR)
    v = load(cacheVR, 'CL'); CL = v.CL;
elseif isfield(q, 'CL')
    CL = q.CL;
else
    fprintf('Running the model (%s), nominal beacons ', ENGINE);
    CL.LAB.A  = model_records(LAB,  'burst', P, F, Nrec);
    CL.ROOM.A = model_records(ROOM, 'burst', P, F, Nrec);
    q.CL = CL; save(cacheRm, '-struct', 'q');
end
Pa = P; Pa.fsim = fs; Fa = ips_filters(Pa);
gNoise = 1/sqrt(Fa.noise_gain);
iC = find(all(abs(LAB.pts - LAB.P0) < 1e-9, 2));
K  = ampA_cal / max(abs(CL.LAB.A.pts(:,1,iC)));      % lab: signal A, beacon 1, centre = 121 counts
G  = ampRoom / mean(max(abs(CL.ROOM.A.cal), [], 1)); % room: centre amplitude = 30 counts

% ---------------- model: position error of every point (signal A, noise only) ----------------
nL = size(LAB.pts, 1); nP = size(ROOM.pts, 1);
eLab = zeros(nL, nMC); eNom = zeros(nP, nMC); offS = zeros(nMC, 4);
for m = 1:nMC
    eLab(:,m)               = sim_errors(LAB,   CL.LAB.A,  K*LAB.gain, nBurst, nCal, gNoise, Fa, fs, c);
    [eNom(:,m), ~, offS(m,:)] = sim_errors(ROOM,  CL.ROOM.A, G*[1 1 1 1], nBurst, nCal, gNoise, Fa, fs, c);
end
simLab = sqrt(mean(eLab.^2, 2)); simNom = sqrt(mean(eNom.^2, 2));
offSim = mean(offS, 1);

% ---------------- measurement: lab grid S4 (errors from make_results.m) ----------------
Tg = readtable(gridCsv, 'TextType', 'string');
sel = Tg.session == "S4" & Tg.signal == "A" & Tg.primary == 1 & Tg.excluded == 0;
meaLab = nan(nL, 1);
for i = find(sel)'
    k = find(all(abs(LAB.pts - [Tg.x_m(i) Tg.y_m(i)]) < 1e-6, 2));
    if ~isempty(k), meaLab(k) = Tg.eM6(i); end
end

% ---------------- measurement: calibration offsets (lab S4 and room S9) and room positions (run 1, table) ----------------
% offsets with the beacon places used for the positions: fitted (lab) and tape (room)
for s = 'AD'
    q = load(fullfile(labDir, ['S4_sig' s '_calib.mat']), 'raw');
    offL.(s) = arrivals(q.raw, fs) - dist3(Bfit, LAB.P0, LAB.z)'/c;
    q = load(fullfile(roomDir, ['S9_sig' s '_calib.mat']), 'raw');
    offM.(s) = arrivals(q.raw, fs) - dist3(Btape, P0, zTable)'/c;
end
t2 = [];
for s = 'AD'
    fn = fullfile(roomDir, ['S9_sig' s '_x125_y125.mat']);
    if isfile(fn), q = load(fn, 't_capture'); if isempty(t2) || q.t_capture < t2, t2 = q.t_capture; end, end
end
mea = cell(nP, 1);
files = dir(fullfile(roomDir, 'S9_sigA_*.mat'));
for f = 1:numel(files)
    nm = erase(files(f).name, '.mat');
    if contains(nm, 'calib'), continue; end
    q = load(fullfile(roomDir, files(f).name));
    key = erase(nm, 'S9_sigA_');
    tt = q.tag(:)';
    k = find(strcmp(fix(:,1), key));
    if ~isempty(k)
        if any(isnan(fix{k,2})), continue; end
        tt = fix{k,2};
    end
    if ~isempty(t2) && q.t_capture >= t2, continue; end           % run 2 is excluded (Section 4.9)
    if contains(lower(string(q.note)), 'floor'), continue; end     % floor captures: no position
    i = find(all(abs(ROOM.pts - tt) < 1e-6, 2));
    if isempty(i), continue; end
    T = arrivals(q.raw, fs); ok = ~isnan(T);
    if sum(ok) >= 3
        p = trilat(Btape(ok,:), zTable, c*(T(ok) - offM.A(ok))', P0);
        mea{i}(end+1) = 1e3*norm(p - tt);
    end
end
meaRoom = cellfun(@(v) mean_or_nan(v), mea);

% ---------------- results ----------------
rmsn = @(x) sqrt(mean(x(~isnan(x)).^2));
fprintf('\n1 x 1 m grid, signal A: RMSE model %.1f mm, measured %.1f mm\n', rmsn(simLab), rmsn(meaLab));
fprintf('Room, signal A, error of every point (mm)\n%-14s %10s %10s\n', 'point (m)', 'model', 'measured');
for i = 1:nP, fprintf('(%4.2f, %4.2f)   %10.1f %10.1f\n', ROOM.pts(i,:), simNom(i), meaRoom(i)); end
fprintf('%-14s %10.1f %10.1f   (median of the points with a position)\n', 'median', medn(simNom), medn(meaRoom));
dev = @(o) 100*c*(o - mean(o));                       % offset of each beacon minus the mean, as a distance (cm)
OFF = [dev(offSim); dev(offL.A); dev(offM.A)];        % rows: model, lab S4, room S9 (signal A)
fprintf('Calibration offset minus the mean (cm), signal A: model %s, lab %s, room %s (room D %s)\n', ...
        mat2str(OFF(1,:), 2), mat2str(OFF(2,:), 2), mat2str(OFF(3,:), 2), mat2str(dev(offM.D), 2));
cMod = [0.30 0.30 0.30]; cTap = [0.55 0.75 0.95]; cMea = [0.85 0.33 0.10];

% ================= figure 1: calibration offset of each beacon =================
f1 = figure('Color', 'w', 'Position', [80 80 900 420]); hold on; grid on; box on
hb = bar(OFF', 'BarWidth', 0.8);
set(hb(1), 'FaceColor', cMod); set(hb(2), 'FaceColor', cTap); set(hb(3), 'FaceColor', cMea);
plot([0.4 4.6], [0 0], 'k-', 'LineWidth', 1, 'HandleVisibility', 'off');
for b = 1:4
    for r = 1:3
        v = OFF(r,b); x = b + (r - 2)*0.8/3;
        if v >= 0, va = 'bottom'; else, va = 'top'; end
        text(x, v, sprintf('%.1f', v), 'HorizontalAlignment', 'center', 'VerticalAlignment', va, ...
             'Tag', 'barLabel', 'FontSize', 9);
    end
end
xlim([0.4 4.6]); yl = 1.3*max(abs(OFF(:))); ylim([-yl yl]);
set(gca, 'XTick', 1:4, 'XTickLabel', {'B1', 'B2', 'B3', 'B4'});
ylabel('offset - mean (cm)');
legend({'model (Simulink)', 'lab grid S4', 'room S9'}, 'Location', 'northwest');
title('Calibration offset of each beacon, as a distance (signal A, M6)', 'FontWeight', 'normal');
save_big(f1, fullfile(outDir, 'fig_compare_offsets.png'));

% ================= figure 2: 1 x 1 m grid, model against measurement =================
cm = ylgnbu(64);
vals = {simLab, meaLab}; geo = {LAB.B, Bfit};      % model: nominal corners, real: fitted beacon places
ttl = {sprintf('(a) Simulink model (M6), RMSE %.1f mm', rmsn(simLab)), sprintf('(b) Real 1 x 1 m grid (M6), RMSE %.1f mm', rmsn(meaLab))};
cmaxG = max([simLab; meaLab]);
f2 = figure('Color', 'w', 'Position', [80 80 900 430]);
ax = zeros(1, 2); pxR = [0.115 0.505];
for s = 1:2
    ax(s) = axes('Position', [pxR(s) 0.15 0.35 0.68]); hold on; box on; grid on
    B = geo{s};
    plot(B([1 2 4 3 1],1), B([1 2 4 3 1],2), ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2);
    plot(B(:,1), B(:,2), 's', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 10);   % beacon place
    for b = 1:4
        text(LAB.B(b,1) + 0.11*sign(LAB.B(b,1) - 0.5), LAB.B(b,2) + 0.11*sign(LAB.B(b,2) - 0.5), sprintf('B%d', b), ...
             'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Tag', 'barLabel', 'FontSize', 9);
    end
    v = vals{s}; ok = ~isnan(v);
    scatter(LAB.pts(ok,1), LAB.pts(ok,2), 60, v(ok), 's', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
    for i = 1:nL                                      % value next to every point (mm)
        if isnan(v(i)), str = 'no pos.'; else, str = sprintf('%.1f', v(i)); end
        text(LAB.pts(i,1) + 0.055, LAB.pts(i,2), str, 'HorizontalAlignment', 'left', ...
             'VerticalAlignment', 'middle', 'Tag', 'barLabel', 'FontSize', 8, 'FontWeight', 'bold');
    end
    colormap(cm); caxis([0 cmaxG]);
    axis equal; xlim([-0.2 1.25]); ylim([-0.2 1.2]);
    set(gca, 'XTick', 0:0.25:1, 'YTick', 0:0.25:1);
    xlabel('x (m)');
    if s == 1, ylabel('y (m)'); else, set(gca, 'YTickLabel', {}); end
    title(ttl{s}, 'FontWeight', 'normal');
end
cb = colorbar(ax(2), 'EastOutside');
set(ax(2), 'Position', [pxR(2) 0.15 0.35 0.68]);
set(cb, 'Position', [0.87 0.15 0.025 0.68]);
ylabel(cb, 'position error (mm)');
save_big(f2, fullfile(outDir, 'fig_compare_grid.png'));

% ================= figure 3: room, model against measurement =================
vals = {simNom, meaRoom}; geo = {ROOM.B, Btape};
ttl = {sprintf('(a) Simulink model (M6), median %.1f mm', medn(simNom)), sprintf('(b) Real room (M6), median %.0f mm', medn(meaRoom))};
cmaxR = max([simNom; meaRoom]);
f3 = figure('Color', 'w', 'Position', [80 80 900 430]);
ax = zeros(1, 2);
for s = 1:2
    ax(s) = axes('Position', [pxR(s) 0.15 0.35 0.68]); hold on; box on; grid on
    B = geo{s};
    plot(B([1 2 4 3 1],1), B([1 2 4 3 1],2), ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2);
    plot(B(:,1), B(:,2), 's', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 9);
    for b = 1:4
        text(B(b,1) + 0.17*sign(B(b,1) - 1.3), B(b,2) + 0.15*sign(B(b,2) - 1.3), sprintf('B%d', b), ...
             'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Tag', 'barLabel', 'FontSize', 9);
    end
    plot(P0(1), P0(2), 'd', 'Color', [0 0.5 0], 'MarkerFaceColor', [0 0.5 0], 'MarkerSize', 8);
    v = vals{s}; ok = ~isnan(v);
    scatter(ROOM.pts(ok,1), ROOM.pts(ok,2), 140, v(ok), 's', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1);
    plot(ROOM.pts(~ok,1), ROOM.pts(~ok,2), 's', 'Color', [0.5 0.5 0.5], 'MarkerSize', 11, 'LineWidth', 1.2);
    for i = 1:nP                                      % value next to every point (mm)
        if isnan(v(i)), str = 'no pos.';
        elseif v(i) < 10, str = sprintf('%.1f', v(i));
        else, str = sprintf('%.0f', v(i)); end
        text(ROOM.pts(i,1) + 0.12, ROOM.pts(i,2), str, 'HorizontalAlignment', 'left', ...
             'VerticalAlignment', 'middle', 'Tag', 'barLabel', 'FontSize', 9, 'FontWeight', 'bold');
    end
    colormap(cm); caxis([0 cmaxR]);
    axis equal; xlim([-0.35 3.0]); ylim([-0.35 3.0]);
    set(gca, 'XTick', 0:0.5:2.5, 'YTick', 0:0.5:2.5);
    xlabel('x (m)');
    if s == 1, ylabel('y (m)'); else, set(gca, 'YTickLabel', {}); end
    title(ttl{s}, 'FontWeight', 'normal');
end
cb = colorbar(ax(2), 'EastOutside');
set(ax(2), 'Position', [pxR(2) 0.15 0.35 0.68]);
set(cb, 'Position', [0.87 0.15 0.025 0.68]);
ylabel(cb, 'position error (mm)');
save_big(f3, fullfile(outDir, 'fig_compare_room.png'));
fprintf('\nSaved fig_compare_offsets.png, fig_compare_grid.png, fig_compare_room.png in %s\n', outDir);


% =========================== functions ===========================
function d = dist3(B, p, z)
  d = sqrt(sum((B - p).^2, 2) + z.^2);
end

function T = arrivals(raw, fs)
% M6 arrival of every beacon: median of the bursts (NaN if fewer than half detected)
  [~, N, nb] = size(raw); T = nan(1, nb);
  for b = 1:nb
    t = arr_m6(double(raw(:,:,b)), fs); ok = ~isnan(t);
    if sum(ok) >= N/2, T(b) = median(t(ok)); end
  end
end

function [e, nb, off] = sim_errors(S, C, g, nBurst, nCal, gN, Fa, fs, c)
% model with noise: position error (mm) and beacons detected at every point, calibration offsets (s)
% g: amplitude scale of each beacon
  nP = size(S.pts, 1); T = nan(nP, 4); Tc = nan(1, 4);
  for b = 1:4
    Tc(b) = med_arrival(g(b)*C.cal(:,b), nCal, S.noise, gN, Fa, fs);
    for i = 1:nP, T(i,b) = med_arrival(g(b)*C.pts(:,b,i), nBurst, S.noise, gN, Fa, fs); end
  end
  off = Tc - dist3(S.B, S.P0, S.z)'/c;
  e = nan(nP, 1); nb = sum(~isnan(T), 2);
  for i = 1:nP
    ok = ~isnan(T(i,:)) & ~isnan(off);
    if sum(ok) >= 3
      p = trilat(S.B(ok,:), S.z, c*(T(i,ok) - off(ok))', S.P0);
      e(i) = 1e3*norm(p - S.pts(i,:));
    end
  end
end

function cm = ylgnbu(n)
  a = [255 255 217; 199 233 180; 127 205 187; 65 182 196; 29 145 192; 34 94 168; 12 44 132]/255;
  cm = interp1(linspace(0, 1, size(a,1)), a, linspace(0, 1, n));
end


function v = medn(x)
  v = median(x(~isnan(x)));
end

function v = mean_or_nan(x)
  if isempty(x), v = NaN; else, v = mean(x); end
end

function T = med_arrival(clean, nB, sig, gN, Fa, fs)
% median arrival of nB bursts with filtered noise (all bursts in one matrix)
  n  = numel(clean);
  nz = sig*gN*filter(Fa.bB, Fa.aB, randn(n+400, nB)); nz = nz(401:end, :);
  X  = min(max(round(2048 + clean(:) + nz), 0), 4095);
  t  = arr_m6(X, fs);
  ok = ~isnan(t);
  if sum(ok) >= nB/2, T = median(t(ok)); else, T = NaN; end
end

function C = model_records(S, sigtype, P, F, Nrec)
% noise-free ADC records (counts, bias removed) of all 4 beacons from the model,
% for the calibration point (C.cal) and every test point (C.pts)
  P.B = S.B; P.h = S.z; P.D_cal_pos = S.P0;
  tx = ips_make_waveform(sigtype, P); P.tx_dur = numel(tx)/P.fsim;
  LSB = P.Vref/2^P.nbits;
  pos = [S.P0; S.pts];
  C.pts = zeros(Nrec, 4, size(S.pts,1));
  useSL = isfield(P, 'engine') && strcmpi(P.engine, 'simulink');
  if useSL, mdl = 'ips_ultrasound_model'; set_param(mdl, 'FastRestart', 'off'); end
  for i = 1:size(pos,1)
    rx = ips_run_once(P, F, tx, pos(i,:), i, false);        % noise off
    if useSL && i == 1, set_param(mdl, 'FastRestart', 'on'); x1 = rx; end
    if useSL && i == 2 && isequal(size(rx), size(x1)) && max(abs(rx(:) - x1(:))) == 0
      warning('Fast Restart did not update the model inputs - running without it (slower).');
      set_param(mdl, 'FastRestart', 'off');
      rx = ips_run_once(P, F, tx, pos(i,:), i, false);
    end
    x  = (rx - P.Vbias)/LSB;
    x  = [x; zeros(max(0, Nrec - size(x,1)), 4)]; x = x(1:Nrec, :);
    if i == 1, C.cal = x; else, C.pts(:,:,i-1) = x; end
    fprintf('.');
  end
  if useSL, set_param(mdl, 'FastRestart', 'off'); end
  fprintf('\n');
end

function t = arr_m6(X, fs)
% M6: 40 kHz matched filter + first arrival, for every column of X (one burst per column).
% Same result as sim_vs_real.m; the matched filter is done with the FFT, which is much faster.
  X = double(X); [n, nb] = size(X); L = round(0.6e-3*fs); m = (0:L-1)';
  tp = sin(2*pi*40e3*m/fs) .* (0.5 - 0.5*cos(2*pi*m/(L-1))); tp = tp/norm(tp);
  h = zeros(n,1); h(1) = 1; h(2:n/2) = 2; h(n/2+1) = 1;
  i1 = round(0.4e-3*fs); i2 = round(2.0e-3*fs);
  Y = X - mean(X(i1:i2,:), 1);
  nf = 2^nextpow2(n + L);
  Z = ifft(fft(Y, nf) .* fft(flipud(tp), nf));              % = filter(flipud(tp), 1, Y)
  env = abs(ifft(fft(real(Z(1:n,:))) .* h));
  t = nan(1, nb);
  for c = 1:nb, t(c) = first_arrival(env(:,c), fs, i1, i2, L); end
end

function t = first_arrival(env, fs, i1, i2, L)
  n = numel(env);
  nzw = env(i1+L:i2); thr = mean(nzw) + 8*std(nzw);
  t = NaN; j = i2;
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


function p = trilat(B2, z, d, p)
  for it = 1:30
    dx = p(1) - B2(:,1); dy = p(2) - B2(:,2);
    rr = sqrt(dx.^2 + dy.^2 + z^2);
    J  = [dx./rr, dy./rr];
    dp = -(J \ (rr - d));
    p  = p + dp';
    if norm(dp) < 1e-7, break; end
  end
end


% ---------------- save the figure 17 cm wide with big text (same as the other scripts) ----------------
function save_big(f, fn)
  big_style(f);
  if exist('exportgraphics', 'file') == 2
    exportgraphics(f, fn, 'Resolution', 600, 'BackgroundColor', 'white');
  else
    print(f, fn, '-dpng', '-r600');
  end
end

function big_style(f)
  W   = fig_width_cm();   % figure width on paper, cm (set in fig_width_cm at the end of the file)
  FS  = 12;     % axis numbers, legend, text in the plot, pt
  FSL = 13;     % axis titles (x and y), pt, bold
  TFS = 11;     % plot title above a plot, pt, not bold (RTU: better none, see KEEP_TITLES)
  LW  = 1.5;    % line width (thin enough to see the results clearly)
  MS  = 6;      % marker size
  KEEP_TITLES = true;   % false = delete the titles inside the figure (RTU: the title is the Word caption)
  ax = findall(f, 'Type', 'axes');
  tg = get(ax, 'Tag');  if ~iscell(tg), tg = {tg}; end                % one name per plot
  tg = lower(tg(:));
  ax = ax(~ismember(tg, {'legend', 'colorbar'}));                     % only the real plots
  % 1) printed size: 17 cm wide (fig_width_cm), same shape as before, a little taller for the bigger text
  set(f, 'Units', 'pixels');  p = get(f, 'Position');
  nr = 1;
  if ~isempty(ax)
    pa = cell2mat(get(ax, {'Position'}));  nr = numel(unique(round(pa(:,2)*20)));   % rows of plots
  end
  H = min(max(W*p(4)/p(3)*(1 + 0.06*nr), 6.5), 17);
  set(f, 'Units', 'centimeters');  q = get(f, 'Position');
  set(f, 'Position', [q(1) q(2) W H], 'Color', 'w', 'PaperUnits', 'centimeters', ...
      'PaperPosition', [0 0 W H], 'PaperSize', [W H]);
  % 2) axis numbers and axis titles
  for k = 1:numel(ax)
    % clear axes: black axis lines 1.2 thick, longer ticks, visible grid, bold axis titles
    set(ax(k), 'FontSize', FS, 'LineWidth', 1.2, 'XColor', 'k', 'YColor', 'k', 'TickDir', 'in', ...
        'TickLength', [0.015 0.025], 'Box', 'on');
    try, set(ax(k), 'GridAlpha', 0.3, 'MinorGridAlpha', 0.12, 'GridColor', [0.3 0.3 0.3]); catch, end
    try, set(ax(k), 'LabelFontSizeMultiplier', FSL/FS, 'TitleFontSizeMultiplier', FSL/FS); catch, end
    set([get(ax(k), 'XLabel') get(ax(k), 'YLabel')], 'FontWeight', 'bold', 'Color', 'k');   % axis titles big and bold
    set(get(ax(k), 'Title'), 'FontWeight', 'normal', 'FontSize', TFS, 'Color', 'k');          % plot title small, not bold
    try, set(get(ax(k), 'Toolbar'), 'Visible', 'off'); catch, end
    if ~KEEP_TITLES, title(ax(k), ''); end
  end
  if ~KEEP_TITLES, try, delete(findall(f, 'Type', 'subplottext')); catch, end, end
  % 3) legends, colour bars, text inside the plots: not smaller than 11 pt
  for o = findall(f, 'Type', 'legend')'
    set(o, 'FontSize', FS - 1);  try, set(o, 'Box', 'on', 'Color', 'w', 'EdgeColor', [0.4 0.4 0.4]); catch, end
  end
  for o = findall(f, 'Type', 'colorbar')', set(o, 'FontSize', FS); end
  for o = findall(f, 'Type', 'text')'                 % (numbers on bars keep their own size)
    if ~strcmp(get(o, 'Tag'), 'barLabel') && get(o, 'FontSize') < FS, set(o, 'FontSize', FS); end
  end
  for o = findall(f, 'Type', 'subplottext')', set(o, 'FontSize', TFS + 1, 'FontWeight', 'normal'); end   % sgtitle
  % 4) thicker lines and bigger markers (long waveforms stay thinner so they do not become a block)
  for o = findall(f, 'Type', 'line')'
    n = numel(get(o, 'XData'));  wmin = LW;  if n > 400, wmin = 1.0; end
    if ~strcmp(get(o, 'LineStyle'), 'none') && get(o, 'LineWidth') < wmin, set(o, 'LineWidth', wmin); end
    if ~strcmp(get(o, 'Marker'), 'none')
      if get(o, 'MarkerSize') < MS, set(o, 'MarkerSize', MS); end
      if strcmp(get(o, 'LineStyle'), 'none') && get(o, 'LineWidth') < 1.5, set(o, 'LineWidth', 1.5); end
      mf = get(o, 'MarkerFaceColor');                      % colourful: fill the markers
      if ischar(mf) && strcmp(mf, 'none') && ~any(strcmp(get(o, 'Marker'), {'+', 'x', '*', '.'}))
        cl = get(o, 'Color');  set(o, 'MarkerFaceColor', 0.35 + 0.65*cl, 'MarkerEdgeColor', cl);
      end
    end
  end
  for t = {'stair', 'errorbar', 'constantline'}
    for o = findall(f, 'Type', t{1})', if get(o, 'LineWidth') < LW, set(o, 'LineWidth', LW); end, end
  end
  for o = findall(f, 'Type', 'quiver')',  if get(o, 'LineWidth') < 1.3, set(o, 'LineWidth', 1.3); end, end
  for o = findall(f, 'Type', 'scatter')', if get(o, 'SizeData') < 40, set(o, 'SizeData', 40); end, end
  for o = findall(f, 'Type', 'bar')', set(o, 'EdgeColor', [0.15 0.15 0.15], 'LineWidth', 0.8); end   % clear bar edges
  drawnow;
  % 5) no overlapping numbers or titles: fewer axis numbers where they are too close,
  %    long titles in two lines (the plot itself is not changed)
  cw = 0.5*FS/72*2.54;                                   % width of one character, cm
  for k = 1:numel(ax)
    u = get(ax(k), 'Units');  set(ax(k), 'Units', 'centimeters');  pc = get(ax(k), 'Position');  set(ax(k), 'Units', u);
    thin_ticks(ax(k), 'Y', pc(4), 1.6*cw);
    if strcmp(get(ax(k), 'XScale'), 'log')
      thin_ticks(ax(k), 'X', pc(3), 5*cw);                % numbers like 10^4
    else
      xt = get(ax(k), 'XTickLabel');  if ischar(xt), xt = cellstr(xt); end
      L = 2*cw;  if ~isempty(xt), L = (max(cellfun(@numel, xt)) + 1)*cw; end
      r = 0;  try, r = get(ax(k), 'XTickLabelRotation'); catch, end
      if r == 0, thin_ticks(ax(k), 'X', pc(3), L); end
    end
    t = get(ax(k), 'Title');  s = get(t, 'String');
    if ischar(s) && size(s, 1) == 1 && numel(s)*cw*TFS/FS*1.05 > pc(3)
      sp = strfind(s, ' ');  sc = [strfind(s, ', ') strfind(s, ': ')] + 1;   % spaces; spaces after , or :
      sc = sc(abs(sc - numel(s)/2) < 0.2*numel(s));                       % a comma near the middle is best
      if ~isempty(sc), sp = sc; end
      if ~isempty(sp)
        [~, i] = min(abs(sp - numel(s)/2));  i = sp(i);
        set(t, 'String', {strtrim(s(1:i)), strtrim(s(i+1:end))});
      end
    end
  end
  % (titles stay where MATLAB puts them; the ticks are inside the box, so they do not touch)
  % 6) bar charts with a legend inside: make the y axis higher, only as much as needed,
  %    so the legend does not cover the bars (or the numbers on them) that are under it
  for k = 1:numel(ax)
    try
      br = findobj(ax(k), 'Type', 'bar');  lg = [];  try, lg = get(ax(k), 'Legend'); catch, end
      if isempty(br) || isempty(lg), continue; end
      loc = lower(get(lg, 'Location'));
      if ~any(strcmp(loc, {'north','northeast','northwest','best'})), continue; end
      drawnow;
      set(lg, 'Units', 'normalized');  ql = get(lg, 'Position');           % in the figure
      u = get(ax(k), 'Units');  set(ax(k), 'Units', 'normalized');  pa = get(ax(k), 'Position');
      set(ax(k), 'Units', 'centimeters');  pc = get(ax(k), 'Position');  set(ax(k), 'Units', u);
      x0 = (ql(1) - pa(1))/pa(3);  x1 = (ql(1) + ql(3) - pa(1))/pa(3);   % legend, part of the plot width
      yb = (ql(2) - pa(2))/pa(4);                                          % bottom of the legend
      xl = get(ax(k), 'XLim');  yl = get(ax(k), 'YLim');  isLog = strcmp(get(ax(k), 'YScale'), 'log');
      xs = [];  ys = [];
      for j = 1:numel(br)
        if isprop(br(j), 'XEndPoints'), xx = get(br(j), 'XEndPoints'); else, xx = get(br(j), 'XData'); end
        xs = [xs xx(:)'];  yy = get(br(j), 'YData');  ys = [ys yy(:)']; %#ok<AGROW>
      end
      xn = (xs - xl(1))/diff(xl);  sel = xn > x0 - 0.06 & xn < x1 + 0.06 & ~isnan(ys) & ys > 0;
      if ~any(sel), continue; end
      tx = findobj(ax(k), 'Type', 'text');  rot = any(arrayfun(@(t) get(t, 'Rotation') ~= 0, tx));
      if rot, lab = 7*0.5*FS/72*2.54/pc(4); else, lab = 1.6*FS/72*2.54/pc(4); end   % numbers above the bars
      if isempty(tx), lab = 0.02; end
      room = yb - 0.03 - lab;  ymax = max(ys(sel));
      if room > 0.2
        if isLog, l1 = log10(yl(1)); top = 10^(l1 + (log10(ymax) - l1)/room);
        else,     top = yl(1) + (ymax - yl(1))/room; end
        if top > yl(2), set(ax(k), 'YLim', [yl(1) top]); end
      end
    catch
    end
  end
  % 7) several colour bars in one row with the same label: keep the label only on the right one
  cb = findall(f, 'Type', 'colorbar');
  if numel(cb) > 1
    pcb = zeros(numel(cb), 2);
    for k = 1:numel(cb), set(cb(k), 'Units', 'normalized'); q = get(cb(k), 'Position'); pcb(k,:) = q(1:2); end
    for k = 1:numel(cb)
      right = abs(pcb(:,2) - pcb(k,2)) < 0.05 & pcb(:,1) > pcb(k,1) + 0.05;
      if any(right), try, cb(k).Label.String = ''; catch, end, end
    end
  end
  % 8) a legend above the plot ('northoutside') together with a title: MATLAB puts both in the same
  %    place. The plot box is made a little lower, the legend goes just above the box and the
  %    title above the legend (only for the top plot of a figure).
  set(f, 'Units', 'centimeters');  q = get(f, 'Position');  Hf = q(4);
  for k = 1:numel(ax)
    try
      lg = ax_legend(ax(k), f);
      if isempty(lg) || ~strcmpi(get(lg, 'Location'), 'northoutside'), continue; end
      t = get(ax(k), 'Title');  s = get(t, 'String');
      if iscell(s), s = strjoin(s, ''); end
      if isempty(strtrim(s)), continue; end                % no title: nothing to do
      u = get(ax(k), 'Units');  set(ax(k), 'Units', 'centimeters');  p = get(ax(k), 'Position');
      higher = false;                                      % is there another plot above this one?
      for j = [1:k-1 k+1:numel(ax)]
        uj = get(ax(j), 'Units');  set(ax(j), 'Units', 'centimeters');  pj = get(ax(j), 'Position');
        set(ax(j), 'Units', uj);
        if pj(2) > p(2) + 0.5*p(4) && pj(1) < p(1) + p(3) && pj(1) + pj(3) > p(1), higher = true; end
      end
      if higher, set(ax(k), 'Units', u); continue; end
      drawnow;
      set(lg, 'Units', 'centimeters');  lp = get(lg, 'Position');
      set(t, 'Units', 'centimeters');  e = get(t, 'Extent');  th = e(4);
      g1 = 0.15;  g2 = 0.2;  mt = 0.15;                    % gaps: box-legend, legend-title, top, cm
      ti = get(ax(k), 'TightInset');                       % room the axis numbers and x title need (cm)
      nb = 0.3;  if ~isempty(get(get(ax(k), 'XLabel'), 'String')), nb = (FS + FSL)*1.3/72*2.54 + 0.3; end
      p(2) = max([p(2), ti(2) + 0.15, nb]);                % the x title must stay inside the figure
      top = Hf - mt - th - g2 - lp(4) - g1;                % new top of the plot box
      if top - p(2) < 3, set(ax(k), 'Units', u); continue; end   % (never make the plot too small)
      p(4) = top - p(2);
      set(lg, 'Position', [p(1) + (p(3) - lp(3))/2, top + g1, lp(3), lp(4)]);   % legend first (it frees
      set(ax(k), 'Position', p);                                                 % the plot), then the plot
      set(t, 'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
          'Position', [0.5, 1 + (g1 + lp(4) + g2)/p(4), 0]);              % (part of the plot height)
      set(ax(k), 'Units', u);
    catch
    end
  end
end

function thin_ticks(a, xy, lenCm, needCm)
  % keep every 2nd (3rd ...) number on an axis when the numbers are closer than needCm
  if ~strcmp(get(a, [xy 'TickMode']), 'auto') || ~strcmp(get(a, [xy 'TickLabelMode']), 'auto'), return; end
  tk = get(a, [xy 'Tick']);  lim = get(a, [xy 'Lim']);
  if numel(tk) < 3, return; end
  v = tk;  if strcmp(get(a, [xy 'Scale']), 'log'), v = log10(tk); lim = log10(lim); end
  gap = lenCm*mean(diff(v))/diff(lim);                   % distance between two numbers, cm
  if gap >= needCm, return; end
  st = ceil(needCm/gap);  i0 = find(abs(v) < 1e-12, 1);   % keep 0 (or 10^0) if it is there
  if isempty(i0), i0 = 1; end
  keep = mod((1:numel(tk)) - i0, st) == 0;
  set(a, [xy 'Tick'], tk(keep));
end

function lg = ax_legend(a, f)
  % the legend of plot a (MATLAB: the Legend property; Octave: the legend box nearest to the top of a)
  lg = [];  try, lg = get(a, 'Legend'); catch, end
  if ~isempty(lg), return; end
  L = findall(f, 'Tag', 'legend');  if isempty(L), return; end
  u = get(a, 'Units');  set(a, 'Units', 'normalized');  p = get(a, 'Position');  set(a, 'Units', u);
  best = inf;
  for l = L(:)'
    ul = get(l, 'Units');  set(l, 'Units', 'normalized');  q = get(l, 'Position');  set(l, 'Units', ul);
    cx = q(1) + q(3)/2;
    if cx < p(1) || cx > p(1) + p(3), continue; end
    d = abs(q(2) - (p(2) + p(4)));
    if d < best, best = d; lg = l; end
  end
end

function w = fig_width_cm()
  % width of every figure on the A4 page, cm. Insert the PNG in Word at this width (100 %).
  w = 17;
end
