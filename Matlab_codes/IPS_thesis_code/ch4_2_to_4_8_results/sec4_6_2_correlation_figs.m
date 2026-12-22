% Fig. 4.9 (Section 4.6.2) and Appendix P7.1, P7.2: received signal and correlation, M5 against M6
clear; clc; close all;

%% Settings (change only here)
S4_DIR   = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'ips_data', 'sec4_2_S4_grid_ABCD_20261126');   % raw data of session S4
SIG_MAIN = 'A';          % signal for Fig. 4.15 and the scan (A = burst, the echo cases)
SIGNALS  = 'ABCD';       % signals for Appendix figure P7.1
MATCH_MM = 2;            % |M5 - M6| below this (mm) = the two methods agree
FS = 12;  FSL = 11;  W = 14.6;  FN = 'Times New Roman';
OUT_DIR = '';            % '' = folder "thesis_figures" next to this script

% Constants as in make_results.m
fs = 500e3;  h = 1.037;  P0 = [0.5 0.5];
Bfit = [0.043 0.079; 1.003 0.018; 0.020 0.985; 0.972 0.964];
dur  = struct('A', 0.375e-3, 'B', 1.0e-3, 'C', 0.65e-3, 'D', 1.54e-3);
ms = 1e3;

if isempty(OUT_DIR)
    scriptDir = fileparts(mfilename('fullpath'));
    if isempty(scriptDir), scriptDir = pwd; end
    OUT_DIR = fullfile(scriptDir, 'thesis_figures');
end
if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end

%% 1) Scan all points and beacons of SIG_MAIN
K = load_cal(S4_DIR, SIG_MAIN, fs, dur);
fprintf('Signal %s, calibration %s\n', SIG_MAIN, K.file);
Lp = dir(fullfile(S4_DIR, ['S4_sig' SIG_MAIN '_x*_y*.mat']));
res = [];   % [file index, beacon, x, y, M5 - M6 (mm), M5 time, M6 time]
for f = 1:numel(Lp)
    if ~isempty(regexp(Lp(f).name, '_r\d+\.mat$', 'once')), continue; end   % primary files only
    D = load(fullfile(S4_DIR, Lp(f).name));
    c = 331.3 + 0.606*file_temp(D);
    xy = xy_from_name(Lp(f).name);
    for b = 1:size(D.raw, 3)
        o = beacon_times(D.raw(:,:,b), K, b, fs);
        if isnan(o.L5) || isnan(o.L6), continue; end
        dd = c*((o.L5 - K.T.s0(b)) - (o.L6 - K.lcal(b)))/fs*1e3;    % d(M5) - d(M6), mm
        res(end+1, :) = [f, b, xy, dd, (o.L5 + K.T.a(b) - 1)/fs, (o.L6 - 1)/fs]; %#ok<AGROW>
    end
end
if isempty(res), error('No records found. Check S4_DIR.'); end

csvFile = fullfile(OUT_DIR, sprintf('correlation_scan_S4_%s.csv', SIG_MAIN));
fid = fopen(csvFile, 'w');
fprintf(fid, 'file,x_m,y_m,beacon,M5_minus_M6_mm,M5_arrival_ms,M6_arrival_ms,agree\n');
for i = 1:size(res, 1)
    fprintf(fid, '%s,%.2f,%.2f,%d,%.1f,%.4f,%.4f,%d\n', Lp(res(i,1)).name, res(i,3), res(i,4), res(i,2), ...
        res(i,5), res(i,6)*ms, res(i,7)*ms, abs(res(i,5)) < MATCH_MM);
end
fclose(fid);
agree = abs(res(:,5)) < MATCH_MM;
fprintf('\n%d beacon records: M5 and M6 agree within %g mm in %d (%.0f %%), median |M5 - M6| %.1f mm\n', ...
    size(res,1), MATCH_MM, sum(agree), 100*mean(agree), median(abs(res(:,5))));
[~, order] = sort(abs(res(:,5)), 'descend');
fprintf('Largest |M5 - M6| differences (M5 shifted by an echo or a changed pulse shape):\n');
for j = 1:min(6, numel(order))
    q = res(order(j), :);
    fprintf('  (%.2f, %.2f) beacon %d: M5 - M6 = %+7.1f mm\n', q(3), q(4), q(2), q(5));
end
fprintf('Full list: %s\n', csvFile);

%% 2) Fig. 4.15: the record with the largest difference
best = res(order(1), :);
fileMain = Lp(best(1)).name;  bMain = best(2);  xyMain = best(3:4);
D = load(fullfile(S4_DIR, fileMain));
o = beacon_times(D.raw(:,:,bMain), K, bMain, fs);
g = corr_trace(D.raw(:,:,bMain), K.T.tpl{bMain}, K.T.a(bMain), fs);
t5 = (o.L5 + K.T.a(bMain) - 1)/fs;   t6 = (o.L6 - 1)/fs;   tp6 = (o.ja - 1)/fs;
c0 = 331.3 + 0.606*file_temp(D);
d0b = sqrt(sum((Bfit(bMain,:) - P0).^2) + h^2);  dTrue = sqrt(sum((Bfit(bMain,:) - xyMain).^2) + h^2);
tTrue = (K.lcal(bMain) - 1)/fs + (dTrue - d0b)/c0;     % expected first arrival from the geometry
tLo = min(t5, t6) - 0.4e-3;  tHi = max(t5, t6) + 1.2e-3;
t = (0:numel(g.y)-1)'/fs;  w = t >= tLo & t <= tHi;
green = [0.15 0.55 0.25];  red = [0.80 0.20 0.20];  blue = [0.12 0.31 0.61];  grey = [0.60 0.66 0.75];

H = 10.5;
fg1 = figure('Units', 'centimeters', 'Position', [2 2 W H], 'Color', 'w');
ax1 = axes('Parent', fg1, 'Position', [0.11 0.59 0.60 0.37]);
hold(ax1, 'on'); box(ax1, 'on'); grid(ax1, 'on');
h1 = plot(ax1, t(w)*ms, g.yb(w), '-', 'Color', grey, 'LineWidth', 0.7);
h2 = plot(ax1, t(w)*ms, g.env(w), '-', 'Color', blue, 'LineWidth', 1.8);
yl = [-1.15 1.15]*max(g.env(w));
h3 = plot(ax1, [t6 t6]*ms, yl, '-',  'Color', green, 'LineWidth', 2.0);
h4 = plot(ax1, [t5 t5]*ms, yl, '--', 'Color', red,   'LineWidth', 2.0);
h5 = plot(ax1, [tTrue tTrue]*ms, yl, ':', 'Color', 'k', 'LineWidth', 1.8);
xlim(ax1, [tLo tHi]*ms); ylim(ax1, yl); set(ax1, 'XTickLabel', []);
ylabel(ax1, 'Signal, ADC counts');
lg1 = legend(ax1, [h1 h2 h3 h4 h5], {'Band-pass signal', 'Envelope', 'M6 first arrival', 'M5 correlation peak', 'Expected (geometry)'}, ...
    'FontSize', FSL, 'Box', 'off');
set(lg1, 'Location', 'none', 'Position', [0.725 0.60 0.27 0.34]);
part_label(ax1, 'a)', FS);

ax2 = axes('Parent', fg1, 'Position', [0.11 0.13 0.60 0.40]);
hold(ax2, 'on'); box(ax2, 'on'); grid(ax2, 'on');
tA = g.tA;  wA = tA >= tLo & tA <= tHi;
g1 = plot(ax2, tA(wA)*ms, g.rn(wA), '-', 'Color', grey, 'LineWidth', 0.7);
g2 = plot(ax2, tA(wA)*ms, g.en(wA), '-', 'Color', blue, 'LineWidth', 1.8);
g3 = plot(ax2, [tLo tHi]*ms, [g.thr g.thr], ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0);
g4 = plot(ax2, t5*ms, interp1(tA, g.en, t5), 'v', 'MarkerSize', 7, 'MarkerFaceColor', red, 'MarkerEdgeColor', red);
g5 = plot(ax2, tp6*ms, interp1(tA, g.en, tp6), 'o', 'MarkerSize', 7, 'MarkerFaceColor', green, 'MarkerEdgeColor', green);
xlim(ax2, [tLo tHi]*ms); ylim(ax2, [-1.1 1.15]);
xlabel(ax2, 'Time after the burst start, ms'); ylabel(ax2, 'Correlation');
lg2 = legend(ax2, [g1 g2 g3 g4 g5], {'Correlation', 'Envelope', 'M6 threshold', 'M5 peak', 'M6 first peak'}, ...
    'FontSize', FSL, 'Box', 'off');
set(lg2, 'Location', 'none', 'Position', [0.725 0.16 0.27 0.34]);
part_label(ax2, 'b)', FS);
style(fg1, [ax1 ax2], FN, FS);
if isprop(lg1, 'ItemTokenSize'), set([lg1 lg2], 'ItemTokenSize', [16 18]); end
save_fig(fg1, OUT_DIR, 'fig_4_15_correlation_first_arrival', W, H);

%% 3) Appendix P7.1: the same point and beacon for signals A-D
H = 12;
pos = {[0.09 0.60 0.40 0.36], [0.58 0.60 0.40 0.36], [0.09 0.16 0.40 0.34], [0.58 0.16 0.40 0.34]};
parts = {'a)', 'b)', 'c)', 'd)'};
fg2 = figure('Units', 'centimeters', 'Position', [3 3 W H], 'Color', 'w');
axs = [];  cap1 = {};
for k = 1:min(4, numel(SIGNALS))
    s = SIGNALS(k);
    ax = axes('Parent', fg2, 'Position', pos{k});  axs(end+1) = ax; %#ok<AGROW>
    fileS = strrep(fileMain, ['_sig' SIG_MAIN '_'], ['_sig' s '_']);
    try
        Ks = load_cal(S4_DIR, s, fs, dur);
        Ds = load(fullfile(S4_DIR, fileS));
        os = beacon_times(Ds.raw(:,:,bMain), Ks, bMain, fs);
        gs = corr_trace(Ds.raw(:,:,bMain), Ks.T.tpl{bMain}, Ks.T.a(bMain), fs);
        dd = (331.3 + 0.606*file_temp(Ds))*((os.L5 - Ks.T.s0(bMain)) - (os.L6 - Ks.lcal(bMain)))/fs*1e3;
        panel(ax, gs, (os.L5 + Ks.T.a(bMain) - 1)/fs, (os.L6 - 1)/fs, FSL);
        text(ax, 0.03, 0.97, sprintf('Signal %s', s), 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', FSL);
        cap1{end+1} = sprintf('%s signal %s (M5 - M6 = %.1f mm)', parts{k}, s, dd); %#ok<AGROW>
    catch err
        text(ax, 0.5, 0.5, sprintf('Signal %s: %s', s, err.message), 'Units', 'normalized', ...
            'HorizontalAlignment', 'center', 'FontSize', FSL, 'Interpreter', 'none');
    end
    part_label(ax, parts{k}, FS);
    if k > 2, xlabel(ax, 'Time, ms'); end
    if mod(k, 2) == 1, ylabel(ax, 'Correlation'); end
end
lgA = bottom_legend(axs(1), FSL);
style(fg2, axs, FN, FS - 1);
save_fig(fg2, OUT_DIR, 'fig_P7_1_correlation_signals', W, H);

%% 4) Appendix P7.2: the four largest M5 - M6 differences
fg3 = figure('Units', 'centimeters', 'Position', [4 4 W H], 'Color', 'w');
axs = [];  cap2 = {};
for k = 1:min(4, numel(order))
    q = res(order(k), :);
    ax = axes('Parent', fg3, 'Position', pos{k});  axs(end+1) = ax; %#ok<AGROW>
    Dk = load(fullfile(S4_DIR, Lp(q(1)).name));
    gk = corr_trace(Dk.raw(:,:,q(2)), K.T.tpl{q(2)}, K.T.a(q(2)), fs);
    panel(ax, gk, q(6), q(7), FSL);
    text(ax, 0.03, 0.97, sprintf('(%.2f, %.2f), beacon %d', q(3), q(4), q(2)), 'Units', 'normalized', ...
        'VerticalAlignment', 'top', 'FontSize', FSL);
    part_label(ax, parts{k}, FS);
    if k > 2, xlabel(ax, 'Time, ms'); end
    if mod(k, 2) == 1, ylabel(ax, 'Correlation'); end
    cap2{end+1} = sprintf('%s (%.2f, %.2f) m, beacon %d, %.1f mm', parts{k}, q(3), q(4), q(2), q(5)); %#ok<AGROW>
end
lgB = bottom_legend(axs(1), FSL);
style(fg3, axs, FN, FS - 1);
save_fig(fg3, OUT_DIR, 'fig_P7_2_correlation_echo_cases', W, H);

%% Captions and numbers for the text
fprintf('\n---- For the text (4.6.2) ----\n');
fprintf('Fig. 4.15 record: %s, beacon %d at (%.2f, %.2f) m\n', fileMain, bMain, xyMain);
fprintf('Expected first arrival from the geometry %.3f ms\n', tTrue*ms);
fprintf('M6 first arrival %.3f ms (%+.1f mm from expected)\n', t6*ms, (t6 - tTrue)*c0*1e3);
fprintf('M5 correlation peak %.3f ms (%+.1f mm from expected): M5 - M6 = %+.0f mm\n', t5*ms, (t5 - tTrue)*c0*1e3, best(5));
fprintf('\nCaptions:\n');
fprintf('Fig. 4.15. Correlation example (S4, signal %s, beacon %d at (%.2f, %.2f) m): a) received signal after the band-pass filter; b) correlation with the calibration template\n', ...
    SIG_MAIN, bMain, xyMain);
fprintf('Fig. P7.1. Correlation of signals A-D with their calibration templates (S4, beacon %d at (%.2f, %.2f) m): %s\n', ...
    bMain, xyMain, strjoin(cap1, '; '));
fprintf('Fig. P7.2. Records with the largest difference between M5 and M6 (S4, signal %s): %s\n', ...
    SIG_MAIN, strjoin(cap2, '; '));
fprintf('\nAll files are in: %s\n', OUT_DIR);

%% ===================== helpers =====================
function K = load_cal(folder, sig, fs, dur)
% Calibration (last calibration file, as in make_results.m): templates + calibration times
    L = dir(fullfile(folder, ['S4_sig' sig '_calib*.mat']));
    if isempty(L), error('no calibration file for signal %s', sig); end
    C = load(fullfile(folder, L(end).name), 'raw');
    K.T = make_templates(C.raw, fs, dur.(sig));  K.T.dur = dur.(sig);  K.file = L(end).name;
    for b = 1:size(C.raw, 3)
        o = beacon_times(C.raw(:,:,b), K, b, fs);
        K.lcal(b) = o.L6;
    end
end

function o = beacon_times(Y, K, b, fs)
% Median over the bursts of M5 (Lc) and M6 (Ll) - as analyse_run in make_results.m
    N = size(Y, 2);  Lc = nan(N,1);  Ll = nan(N,1);  ja = nan(N,1);  tk = nan(N,1);
    for k = 1:N
        y = double(Y(:,k));
        tk(k) = env_time(y, fs);
        if ~isnan(tk(k)), Lc(k) = xc_lag(y, K.T.tpl{b}, K.T.a(b), tk(k), fs); end
        [Ll(k), ja(k)] = mf_first(y, K.T.tpl{b}, K.T.a(b), K.T.dur, fs);
    end
    o.L5 = NaN; o.L6 = NaN; o.ja = NaN;
    if sum(~isnan(tk)) >= N/2, o.L5 = median(Lc(~isnan(Lc))); end
    if sum(~isnan(Ll)) >= N/2, o.L6 = median(Ll(~isnan(Ll))); o.ja = median(ja(~isnan(ja))); end
end

function g = corr_trace(Y, tpl, a, fs)
% Averaged record, its band-pass envelope and its correlation with the template (for plotting)
    Y = double(Y);  y = median(Y - mean(Y(300:1000,:), 1), 2);  n = numel(y);  nfft = 8192;
    H = bp_hilb(n, fs);
    g.y = y;  g.yb = real(ifft(fft(y).*H));  g.env = movmean(abs(ifft(fft(y).*H)), 13);
    r = real(ifft(fft(y, nfft) .* conj(fft(tpl, nfft))));  r = r(1:n);
    e = abs(ifft(fft(r, nfft).*hilb(nfft)));  e = e(1:n);
    sn = std(y(300:1000))*norm(tpl);  pk = max(e(300:end));
    g.rn = r/pk;  g.en = e/pk;  g.thr = max(0.5, 4.5*sn/pk);
    g.tA = ((1:n)' + a - 1)/fs;               % template start i -> arrival time
end

function panel(ax, g, t5, t6, FSL)
    green = [0.15 0.55 0.25];  red = [0.80 0.20 0.20];  blue = [0.12 0.31 0.61];  grey = [0.75 0.79 0.85];
    tLo = min(t5, t6) - 0.3e-3;  tHi = max(t5, t6) + 1.0e-3;  w = g.tA >= tLo & g.tA <= tHi;
    hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
    plot(ax, g.tA(w)*1e3, g.rn(w), '-', 'Color', grey, 'LineWidth', 0.6);
    plot(ax, g.tA(w)*1e3, g.en(w), '-', 'Color', blue, 'LineWidth', 1.8);
    plot(ax, [t6 t6]*1e3, [-1.1 1.1], '-',  'Color', green, 'LineWidth', 2.0);
    plot(ax, [t5 t5]*1e3, [-1.1 1.1], '--', 'Color', red,   'LineWidth', 2.0);
    xlim(ax, [tLo tHi]*1e3); ylim(ax, [-1.1 1.4]); set(ax, 'FontSize', FSL);
end

function lg = bottom_legend(ax, FSL)
    green = [0.15 0.55 0.25];  red = [0.80 0.20 0.20];  blue = [0.12 0.31 0.61];
    hl = [plot(ax, NaN, NaN, '-', 'Color', blue, 'LineWidth', 1.8), ...
          plot(ax, NaN, NaN, '-', 'Color', green, 'LineWidth', 2.0), ...
          plot(ax, NaN, NaN, '--', 'Color', red, 'LineWidth', 2.0)];
    lg = legend(ax, hl, {'Correlation envelope', 'M6 first arrival', 'M5 correlation peak'}, 'FontSize', FSL, 'Box', 'off');
    if isprop(lg, 'NumColumns'), set(lg, 'NumColumns', 3); end
    set(lg, 'Location', 'none', 'Position', [0.12 0.005 0.76 0.045]);
end

function part_label(ax, s, FS)
    text(ax, 0.97, 0.07, s, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', FS, 'FontWeight', 'bold');
end

function style(fg, axs, FN, FS)
    set(axs, 'FontName', FN, 'FontSize', FS, 'LineWidth', 0.7);
    set(findall(fg, 'Type', 'text'), 'FontName', FN);
    set(findall(fg, 'Type', 'legend'), 'FontName', FN);
end

function save_fig(fg, outDir, name, W, H)
    pngFile = fullfile(outDir, [name '.png']);
    if exist('exportgraphics', 'file') == 2 || exist('exportgraphics', 'builtin') == 5
        exportgraphics(fg, pngFile, 'Resolution', 600, 'BackgroundColor', 'white');
        if ispc, exportgraphics(fg, fullfile(outDir, [name '.emf']), 'ContentType', 'vector'); end
    else
        set(fg, 'PaperUnits', 'centimeters', 'PaperPosition', [0 0 W H]);
        print(fg, pngFile, '-dpng', '-r600');
    end
    fprintf('Saved: %s\n', pngFile);
end

function T = file_temp(D)
    T = 22;  if isfield(D, 'temp'), T = double(D.temp); end
end

function xy = xy_from_name(name)
    tok = regexp(name, '_x(\d+)_y(\d+)', 'tokens', 'once');
    xy = [str2double(tok{1}) str2double(tok{2})] / 100;
end

%% ========== the same functions as make_results.m ==========
function T = make_templates(raw, fs, dur)
  [n, ~, nb] = size(raw);
  for b = 1:nb
    Y = double(squeeze(raw(:,:,b)));  w = mean(Y - mean(Y(300:1000,:),1), 2);
    tt = env_time(w, fs);
    if isnan(tt), j = 1500; else, j = round(tt*fs); end
    s0 = max(301, j - round(0.1e-3*fs));  e0 = min(n, j + round((dur + 0.6e-3)*fs));
    seg = w(s0:e0);  M = numel(seg);  m = round(0.1*M);
    tap = ones(M,1); r = 0.5 - 0.5*cos(pi*(0:m-1)'/m); tap(1:m) = r; tap(end-m+1:end) = flipud(r);
    T.tpl{b} = seg .* tap;  T.s0(b) = s0;  T.a(b) = j - s0;
  end
end

function [L, ja] = mf_first(y, tpl, a, dur, fs)
  n = numel(y); M = numel(tpl); nfft = 8192; ja = NaN;
  y = y - mean(y(300:1000)); sy = std(y(300:1000)); sn = sy*norm(tpl);
  r = real(ifft(fft(y,nfft) .* conj(fft(tpl,nfft))));
  e = abs(ifft(fft(r).*hilb(nfft)));
  lo = 300; hi = n - M + 1;
  if hi <= lo + 2, L = NaN; return; end
  seg = e(lo:hi); pk = max(seg);
  if pk < 6*sn, L = NaN; return; end
  i = find(seg > max(0.5*pk, 4.5*sn), 1);
  while i < numel(seg) && seg(i+1) >= seg(i), i = i + 1; end
  ja = lo + i - 1 + a;
  env = movmean(abs(ifft(fft(y).*bp_hilb(n, fs))), 13);
  en = mean(env(300:1000));
  g1 = max(301, ja - round(0.35e-3*fs)); g2 = min(n, ja + round((dur + 0.5e-3)*fs));
  if g2 <= g1 + 2, L = NaN; return; end
  pe = max(env(g1:g2)); thr = max(0.3*pe, 3*en);
  j = find(env(g1:g2) > thr, 1) + g1 - 1;
  if isempty(j), L = NaN; return; end
  jmin = max(301, j - round(0.25e-3*fs));
  while j > jmin && env(j-1) > thr, j = j - 1; end
  e0 = env(j-1); e1 = env(j);
  if e1 > e0, L = (j - 1) + (thr - e0)/(e1 - e0); else, L = j; end
end

function [Lc, Lf] = xc_lag(y, tpl, a, tk, fs)
  n = numel(y); M = numel(tpl); nfft = 8192;
  y = y - mean(y(300:1000));
  r = real(ifft(fft(y,nfft) .* conj(fft(tpl,nfft))));
  e = abs(ifft(fft(r).*hilb(nfft)));
  ie = round(tk*fs) - a;  W = round(0.4e-3*fs);
  lo = max(1, ie - W); hi = min(n - M + 1, ie + W);
  if hi <= lo + 2, Lc = NaN; Lf = NaN; return; end
  [~, k] = max(e(lo:hi)); ic = lo + k - 1;
  Lc = ic + parab(e, ic);
  hw = round(fs/40e3/2);  lo2 = max(lo, ic - hw); hi2 = min(hi, ic + hw);
  [~, k] = max(r(lo2:hi2)); ifn = lo2 + k - 1;
  Lf = ifn + parab(r, ifn);
end

function dlt = parab(v, i)
  if i <= 1 || i >= numel(v), dlt = 0; return; end
  a = v(i-1); b = v(i); c = v(i+1); den = a - 2*b + c;
  if den == 0, dlt = 0; else, dlt = 0.5*(a - c)/den; end
  dlt = max(-0.5, min(0.5, dlt));
end

function H = bp_hilb(n, fs)
  f = (0:n-1)'*fs/n; f(f > fs/2) = f(f > fs/2) - fs; af = abs(f);
  H = zeros(n,1); H(af >= 34e3 & af <= 46e3) = 1;
  m = af > 30e3 & af < 34e3; H(m) = 0.5 - 0.5*cos(pi*(af(m) - 30e3)/4e3);
  m = af > 46e3 & af < 50e3; H(m) = 0.5 + 0.5*cos(pi*(af(m) - 46e3)/4e3);
  H = H .* hilb(n);
end

function [tt, pk, nz] = env_time(y, fs)
  n = numel(y); y = y - mean(y(300:1000)); nz = std(y(300:1000));
  env = movmean(abs(ifft(fft(y).*hilb(n))), 13);
  pk = max(env(300:end));
  if pk < max(8*nz, 8), tt = NaN; return; end
  j = find(env(300:end) > 0.3*pk, 1) + 299;
  if isempty(j), tt = NaN; else, tt = j/fs; end
end

function hh = hilb(n)
  hh = zeros(n,1); hh(1) = 1;
  if mod(n,2) == 0, hh(2:n/2) = 2; hh(n/2+1) = 1; else, hh(2:(n+1)/2) = 2; end
end
