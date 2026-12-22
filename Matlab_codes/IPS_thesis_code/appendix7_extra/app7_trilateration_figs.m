% Appendix P7.3: distance circles with the true and estimated positions (S4 grid, S9 room)
clear; clc; close all;

%% Settings (change only here)
% ---- grid (S4) ----
S4_DIR    = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'ips_data', 'sec4_2_S4_grid_ABCD_20261126');
SIG       = 'D';            % signal: 'A' burst or 'D' m-sequence
METHOD    = 'M6';           % 'M6' matched filter or 'M4' envelope method
GRID_MAIN = [0.50 1.00];    % point for the text figure (row y = 1 m has the largest errors)
GRID_APP  = [0.25 0.75; 1.00 0.00; 0.00 0.00; 0.75 0.25];   % points for the appendix figure
ZOOM_GRID = 25;             % half-width of the zoom window, mm
% ---- room (S9) ----
S9_DIR    = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'ips_data', 'sec4_9_S9_room_20261207');
ROOM_SIG  = 'D';
ROOM_MAIN = [0.50 1.25];    % point for the room figure (largest error); e.g. [1.25 0.50] = best
ZOOM_ROOM = 250;            % half-width of the zoom window, mm
% ---- figure ----
FS = 12;  FSL = 11;  W = 14.6;  FN = 'Times New Roman';
OUT_DIR = '';               % '' = folder "thesis_figures" next to this script

% Constants as in make_results.m
fs = 500e3;  h = 1.037;  P0 = [0.5 0.5];
Bfit = [0.043 0.079; 1.003 0.018; 0.020 0.985; 0.972 0.964];   % beacon positions fitted from S3
dur  = struct('A', 0.375e-3, 'B', 1.0e-3, 'C', 0.65e-3, 'D', 1.54e-3);
cols = [0.12 0.31 0.61; 0.80 0.20 0.20; 0.20 0.55 0.30; 0.55 0.25 0.60];   % beacons 1-4

if isempty(OUT_DIR)
    scriptDir = fileparts(mfilename('fullpath'));
    if isempty(scriptDir), scriptDir = pwd; end
    OUT_DIR = fullfile(scriptDir, 'thesis_figures');
end
if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end

%% ===== GRID (S4) =====
% calibration (last calibration file of the session, as in make_results.m)
L = dir(fullfile(S4_DIR, ['S4_sig' SIG '_calib*.mat']));
if isempty(L), error('No S4 calibration file for signal %s in %s', SIG, S4_DIR); end
calFile = L(end).name;
C = load(fullfile(S4_DIR, calFile), 'raw');
T = make_templates(C.raw, fs, dur.(SIG));
Rc = analyse_mf(C.raw, T, fs, dur.(SIG));
tcal = Rc.t(:);  lcal = Rc.Ll(:);
d0 = sqrt(sum((Bfit - P0).^2, 2) + h^2);
fprintf('S4 signal %s, %s, calibration %s\n', SIG, METHOD, calFile);

% every grid point
Lp = dir(fullfile(S4_DIR, ['S4_sig' SIG '_x*_y*.mat']));
G = struct('xy', {}, 'd', {}, 'est', {}, 'err', {});
for i = 1:numel(Lp)
    if ~isempty(regexp(Lp(i).name, '_r\d+\.mat$', 'once')), continue; end   % primary files only
    D = load(fullfile(S4_DIR, Lp(i).name));
    temp = 22;  if isfield(D, 'temp'), temp = double(D.temp); end
    c = 331.3 + 0.606*temp;
    R = analyse_mf(D.raw, T, fs, dur.(SIG));
    if strcmp(METHOD, 'M4'), d = c*(R.t(:) - (tcal - d0/c));
    else,                    d = d0 + c*(R.Ll(:) - lcal)/fs; end
    xy = xy_from_name(Lp(i).name);
    est = solve_pos([Bfit h*ones(4,1)], d, P0);
    G(end+1) = struct('xy', xy, 'd', d, 'est', est, 'err', 1e3*norm(est - xy)); %#ok<SAGROW>
end
e = [G.err];
fprintf('%d points: RMSE %.1f mm, max %.1f mm (should match Table 4.14)\n', numel(e), sqrt(mean(e(~isnan(e)).^2)), max(e));
fprintf('Errors per point (mm):\n');
for i = 1:numel(G), fprintf('  (%.2f, %.2f) %5.1f\n', G(i).xy, G(i).err); end

% ---- text figure: a) whole area, b) zoom ----
k = find_point(G, GRID_MAIN);
H = 8.0;
fg = figure('Units', 'centimeters', 'Position', [2 2 W H], 'Color', 'w');
ax1 = axes('Parent', fg, 'Position', [0.10 0.14 0.38 0.80]);
draw_full(ax1, Bfit, h, G(k), cols, [0 1 0 1], FS, FSL);
part_label(ax1, 'a)', FS);
ax2 = axes('Parent', fg, 'Position', [0.61 0.14 0.37 0.80]);
draw_zoom(ax2, Bfit, h, G(k), cols, ZOOM_GRID, FS, FSL);
part_label(ax2, 'b)', FS);
style(fg, [ax1 ax2], FN, FS);
save_fig(fg, OUT_DIR, 'fig_4_x_trilateration_grid', W, H);
fprintf('\nCaption (4.4.1):\nFig. 4.x. Position estimation at (%.2f, %.2f) m (S4, signal %s, %s): a) distance circles of the four beacons; b) zoom around the point, error %.1f mm\n(squares - beacons, lines - distance circles, x - true position, dot - estimate)\n', ...
    G(k).xy, SIG, METHOD, G(k).err);

% ---- appendix figure: zoom at four more points ----
H = 13;
fg2 = figure('Units', 'centimeters', 'Position', [3 3 W H], 'Color', 'w');
pos = {[0.10 0.57 0.36 0.38], [0.60 0.57 0.36 0.38], [0.10 0.08 0.36 0.38], [0.60 0.08 0.36 0.38]};
parts = {'a)', 'b)', 'c)', 'd)'};  cap = {};  axs = [];
for j = 1:min(4, size(GRID_APP, 1))
    kk = find_point(G, GRID_APP(j, :));
    ax = axes('Parent', fg2, 'Position', pos{j});  axs(end+1) = ax; %#ok<AGROW>
    draw_zoom(ax, Bfit, h, G(kk), cols, ZOOM_GRID, FS - 1, FSL);
    part_label(ax, parts{j}, FS);
    cap{end+1} = sprintf('%s (%.2f, %.2f) m, %.1f mm', parts{j}, G(kk).xy, G(kk).err); %#ok<AGROW>
end
style(fg2, axs, FN, FS - 1);
save_fig(fg2, OUT_DIR, 'fig_P7_3_trilateration_grid', W, H);
fprintf('\nCaption (Appendix 7):\nFig. P7.3. Distance circles near four grid points (S4, signal %s, %s; zoom +-%d mm): %s\n', ...
    SIG, METHOD, ZOOM_GRID, strjoin(cap, '; '));

%% ===== ROOM (S9) =====
if ~exist(S9_DIR, 'dir')
    fprintf('\nRoom folder not found (%s): room figure skipped.\n', S9_DIR);
else
    Btape = [0.00 0.00; 2.52 0.00; -0.01 2.65; 2.67 2.60];      % tape geometry (Table 4.21)
    hB = 1.55; hTxF = 0.08; zTable = 0.775; zFloor = hB - hTxF;
    P0r = [1.25 1.25]; temp = 22; cr = 331.3 + 0.606*temp;
    fix = {'x125_y050_r2', [1.25 0.25]; 'x020_y125', [2.00 1.25]; 'x025_y250', NaN};
    t2 = datetime(9999, 1, 1);                                     % start of run 2 (excluded)
    for s = 'AD'
        fn = fullfile(S9_DIR, ['S9_sig' s '_x125_y125.mat']);
        if isfile(fn), q = load(fn, 't_capture'); t2 = min(t2, q.t_capture); end
    end
    q = load(fullfile(S9_DIR, ['S9_sig' ROOM_SIG '_calib.mat']), 'raw');
    Tc = room_arrivals(q.raw, fs);
    o = Tc - distf(Btape, P0r, zTable)/cr;
    files = dir(fullfile(S9_DIR, ['S9_sig' ROOM_SIG '_*.mat']));
    Gr = struct('xy', {}, 'd', {}, 'est', {}, 'err', {}, 'z', {}, 'key', {});
    for f = 1:numel(files)
        nm = erase(files(f).name, '.mat');
        if contains(nm, 'calib'), continue; end
        q = load(fullfile(S9_DIR, files(f).name));
        key = erase(nm, ['S9_sig' ROOM_SIG '_']);  tt = q.tag(:)';
        kf = find(strcmp(fix(:,1), key));
        if ~isempty(kf)
            if any(isnan(fix{kf,2})), continue; end
            tt = fix{kf,2};
        end
        if q.t_capture >= t2, continue; end
        if contains(lower(string(q.note)), 'floor'), z = zFloor; else, z = zTable; end
        Ta = room_arrivals(q.raw, fs);
        if sum(~isnan(Ta)) < 3, continue; end
        d = cr*(Ta - o);
        ok = ~isnan(d);
        p = room_trilat(Btape(ok,:), z, d(ok), P0r);
        Gr(end+1) = struct('xy', tt, 'd', d, 'est', p, 'err', 1e3*norm(p - tt), 'z', z, 'key', key); %#ok<SAGROW>
    end
    fprintf('\nRoom, signal %s, M6: %d captures with at least 3 beacons\n', ROOM_SIG, numel(Gr));
    for i = 1:numel(Gr)
        fprintf('  %-14s (%.2f, %.2f) -> (%.3f, %.3f), %d beacons, error %5.0f mm\n', Gr(i).key, Gr(i).xy, ...
            Gr(i).est, sum(~isnan(Gr(i).d)), Gr(i).err);
    end
    kr = find_point(Gr, ROOM_MAIN);
    H = 8.0;
    fg3 = figure('Units', 'centimeters', 'Position', [4 4 W H], 'Color', 'w');
    ax1 = axes('Parent', fg3, 'Position', [0.10 0.14 0.38 0.80]);
    draw_full(ax1, Btape, Gr(kr).z, Gr(kr), cols, [0 2.5 0 2.5], FS, FSL);
    part_label(ax1, 'a)', FS);
    ax2 = axes('Parent', fg3, 'Position', [0.61 0.14 0.37 0.80]);
    draw_zoom(ax2, Btape, Gr(kr).z, Gr(kr), cols, ZOOM_ROOM, FS, FSL);
    part_label(ax2, 'b)', FS);
    style(fg3, [ax1 ax2], FN, FS);
    save_fig(fg3, OUT_DIR, 'fig_4_x_trilateration_room', W, H);
    fprintf('\nCaption (4.9.3):\nFig. 4.x. Position estimation in the room at (%.2f, %.2f) m (S9, signal %s, M6): a) distance circles; b) zoom around the point, error %.0f mm\n', ...
        Gr(kr).xy, ROOM_SIG, Gr(kr).err);
end
fprintf('\nAll files are in: %s\n', OUT_DIR);

%% ===================== drawing =====================
function draw_full(ax, B, z, g, cols, area, FS, FSL)
% Whole area: beacons, distance circles, true and estimated position
    hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on'); axis(ax, 'equal');
    plot(ax, area([1 2 2 1 1]), area([3 3 4 4 3]), ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.8);
    th = linspace(0, 2*pi, 720);
    for b = 1:size(B, 1)
        if isnan(g.d(b)) || g.d(b) <= z, continue; end
        r = sqrt(g.d(b)^2 - z^2);                      % horizontal distance = circle radius
        plot(ax, B(b,1) + r*cos(th), B(b,2) + r*sin(th), '-', 'Color', cols(b,:), 'LineWidth', 1.8);
    end
    for b = 1:size(B, 1)
        plot(ax, B(b,1), B(b,2), 's', 'MarkerSize', 7, 'MarkerFaceColor', cols(b,:), 'MarkerEdgeColor', 'k');
        dx = -0.06*(area(2)-area(1)); if B(b,1) > mean(area(1:2)), dx = -dx; end
        dy = -0.06*(area(4)-area(3)); if B(b,2) > mean(area(3:4)), dy = -dy; end
        text(ax, B(b,1) + dx, B(b,2) + dy, sprintf('SIG%d', b), 'FontSize', FSL, 'HorizontalAlignment', 'center');
    end
    plot(ax, g.xy(1), g.xy(2), 'kx', 'MarkerSize', 9, 'LineWidth', 2.0);
    plot(ax, g.est(1), g.est(2), 'ko', 'MarkerSize', 7, 'MarkerFaceColor', 'k');
    m = 0.15*(area(2)-area(1));
    xlim(ax, [area(1)-m area(2)+m]); ylim(ax, [area(3)-m area(4)+m]);
    xlabel(ax, 'x, m'); ylabel(ax, 'y, m'); set(ax, 'FontSize', FS);
end

function draw_zoom(ax, B, z, g, cols, Wmm, FS, FSL)
% Zoom around the true point: arcs of the circles, true point (x) and estimate (o), in mm
    hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on'); axis(ax, 'equal');
    for b = 1:size(B, 1)
        if isnan(g.d(b)) || g.d(b) <= z, continue; end
        r = sqrt(g.d(b)^2 - z^2);
        th0 = atan2(g.xy(2) - B(b,2), g.xy(1) - B(b,1));
        span = min(pi, 3*Wmm/1e3/r);
        th = linspace(th0 - span, th0 + span, 2000);
        px = (B(b,1) + r*cos(th) - g.xy(1))*1e3;  py = (B(b,2) + r*sin(th) - g.xy(2))*1e3;
        plot(ax, px, py, '-', 'Color', cols(b,:), 'LineWidth', 1.8);
    end
    plot(ax, 0, 0, 'kx', 'MarkerSize', 10, 'LineWidth', 2.2);
    plot(ax, (g.est(1) - g.xy(1))*1e3, (g.est(2) - g.xy(2))*1e3, 'ko', 'MarkerSize', 7, 'MarkerFaceColor', 'k');
    xlim(ax, [-Wmm Wmm]); ylim(ax, [-Wmm Wmm]);
    xlabel(ax, '\Deltax, mm'); ylabel(ax, '\Deltay, mm'); set(ax, 'FontSize', FS);
    text(ax, 0.03, 0.97, {sprintf('(%.2f, %.2f) m', g.xy), sprintf('error %.1f mm', g.err)}, 'Units', 'normalized', ...
        'VerticalAlignment', 'top', 'FontSize', FSL, 'BackgroundColor', 'w');
end

function part_label(ax, s, FS)
    text(ax, 0.97, 0.06, s, 'Units', 'normalized', 'HorizontalAlignment', 'right', ...
        'FontSize', FS, 'FontWeight', 'bold', 'BackgroundColor', 'w');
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

function k = find_point(G, xy)
    D = reshape([G.xy], 2, []).';
    [dmin, k] = min(sum((D - xy).^2, 2));
    if sqrt(dmin) > 0.01, warning('Point (%.2f, %.2f) not found, using (%.2f, %.2f)', xy, D(k,:)); end
end

function xy = xy_from_name(name)
    tok = regexp(name, '_x(\d+)_y(\d+)', 'tokens', 'once');
    xy = [str2double(tok{1}) str2double(tok{2})] / 100;
end

%% ========== grid processing: the same functions as make_results.m ==========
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

function R = analyse_mf(raw, T, fs, dur)
  % M4 arrival (envelope 30 %) and M6 arrival (matched filter + first arrival), median of the bursts
  [~, N, nb] = size(raw);
  R.t = nan(1,nb); R.Ll = nan(1,nb);
  for b = 1:nb
    tk = nan(N,1); Ll = nan(N,1);
    for k = 1:N
      y = double(raw(:,k,b));
      tk(k) = env_time(y, fs);
      Ll(k) = mf_first(y, T.tpl{b}, T.a(b), dur, fs);
    end
    if sum(~isnan(tk)) >= N/2, R.t(b) = median(tk(~isnan(tk))); end
    if sum(~isnan(Ll)) >= N/2, R.Ll(b) = median(Ll(~isnan(Ll))); end
  end
end

function L = mf_first(y, tpl, a, dur, fs)
  n = numel(y); M = numel(tpl); nfft = 8192;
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

function p = solve_pos(B, d, P0)
  ok = ~isnan(d(:));
  if sum(ok) < 3, p = [NaN NaN]; return; end
  B = B(ok,:); d = d(ok); p = P0;
  for it = 1:30
    dx = p(1) - B(:,1); dy = p(2) - B(:,2);
    rr = sqrt(dx.^2 + dy.^2 + B(:,3).^2);
    J = [dx./rr, dy./rr]; dp = -(J \ (rr - d)); p = p + dp';
    if norm(dp) < 1e-7, break; end
  end
end

%% ========== room processing: the same functions as analyse_room_lengths.m ==========
function d = distf(G, P, z)
  d = sqrt(sum((G - P).^2, 2) + z^2);
end

function T = room_arrivals(raw, fs)
  [~, N, nb] = size(raw); Tb = nan(N, nb);
  for b = 1:nb
    for k = 1:N
      x = double(raw(:,k,b)); Tb(k,b) = arr_m6(x(:), fs);
    end
  end
  nv = sum(~isnan(Tb), 1)';
  T = nan(nb, 1);
  for b = 1:nb
    if nv(b) >= N/2, T(b) = median(Tb(~isnan(Tb(:,b)), b)); end
  end
end

function t = arr_m6(x, fs)     % M6: 40 kHz matched filter, first arrival
  n = numel(x); L = round(0.6e-3*fs); m = (0:L-1)';
  tp = sin(2*pi*40e3*m/fs) .* (0.5 - 0.5*cos(2*pi*m/(L-1))); tp = tp/norm(tp);
  h = zeros(n,1); h(1) = 1; h(2:n/2) = 2; h(n/2+1) = 1;
  i1 = round(0.4e-3*fs); i2 = round(2.0e-3*fs);
  y = x - mean(x(i1:i2));
  env = abs(ifft(fft(filter(flipud(tp), 1, y)).*h));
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

function p = room_trilat(B2, z, d, p)
  for it = 1:30
    dx = p(1) - B2(:,1); dy = p(2) - B2(:,2);
    rr = sqrt(dx.^2 + dy.^2 + z^2);
    J  = [dx./rr, dy./rr];
    dp = -(J \ (rr - d));
    p  = p + dp';
    if norm(dp) < 1e-7, break; end
  end
end
