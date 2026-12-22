% Section 4.9: room session S9, figures for the thesis (method M6, run 1)
% Fig. 1 room map with the error of every point (signals A and D), Fig. 2 envelope method M1 against
% matched filter M6 at one beacon,
% Fig. 3 ranging error of each beacon, signal A against signal D, and repeatability against accuracy
clear; close all

% ---------------- settings (same as sec4_9_room_analysis.m) ----------------
folder = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'ips_data', 'sec4_9_S9_room_20261207');
B2     = [0.00 0.00; 2.52 0.00; -0.01 2.65; 2.67 2.60];   % beacon x, y from the tape distances (m)
hB = 1.55; hTxF = 0.08; zTable = 0.775; zFloor = hB - hTxF;
P0 = [1.25 1.25]; temp = 22; c = 331.3 + 0.606*temp; fs = 500e3;
fix = {'x125_y050_r2', [1.25 0.25];  'x020_y125', [2.00 1.25];  'x025_y250', NaN};
exKey = 'x050_y050'; exBeacon = 2; exBurst = 1;              % example for Fig. 2 (signal A)
if ~isfile(fullfile(folder, 'S9_sigA_calib.mat')), error('Room data not found: check the folder path at the top'); end
outDir = folder;

dist = @(G, P, z) sqrt(sum((G - P).^2, 2) + z^2);

% start of run 2 (excluded: calibration not at P0, transmitter repaired)
t2 = [];
for s = 'AD'
    fn = fullfile(folder, ['S9_sig' s '_x125_y125.mat']);
    if isfile(fn), q = load(fn, 't_capture'); if isempty(t2) || q.t_capture < t2, t2 = q.t_capture; end, end
end

% calibration at the room centre (M6)
for s = 'AD'
    q = load(fullfile(folder, ['S9_sig' s '_calib.mat']), 'raw');
    off.(s) = arrivals(q.raw, fs) - dist(B2, P0, zTable)'/c;
end

% ---------------- run 1 captures ----------------
C = struct('key', {}, 'sig', {}, 'tt', {}, 'z', {}, 'p', {}, 'err', {}, 'rerr', {}, 'spr', {}, 'nb', {}, 'floor', {});
files = dir(fullfile(folder, 'S9_sig*.mat'));
for f = 1:numel(files)
    nm = erase(files(f).name, '.mat');
    if contains(nm, 'calib'), continue; end
    q = load(fullfile(folder, files(f).name));
    s = char(q.signal); key = erase(nm, ['S9_sig' s '_']);
    tt = q.tag(:)';
    k = find(strcmp(fix(:,1), key));
    if ~isempty(k)
        if any(isnan(fix{k,2})), continue; end
        tt = fix{k,2};
    end
    if ~isempty(t2) && q.t_capture >= t2, continue; end
    isFloor = contains(lower(string(q.note)), 'floor');
    if isFloor, z = zFloor; else, z = zTable; end
    [T, Ts] = arrivals(q.raw, fs); ok = ~isnan(T);
    d = c*(T - off.(s));
    r = struct('key', key, 'sig', s, 'tt', tt, 'z', z, 'p', [NaN NaN], 'err', NaN, ...
               'rerr', 1e3*(d - dist(B2, tt, z)'), 'spr', 1e3*c*Ts, 'nb', sum(ok), 'floor', isFloor);
    if sum(ok) >= 3
        r.p = trilat(B2(ok,:), z, d(ok)', P0);
        r.err = 1e3*norm(r.p - tt);
    end
    C(end+1) = r; %#ok<SAGROW>
end
sA = [C.sig] == 'A'; sD = [C.sig] == 'D'; hasP = ~isnan([C.err]);
fprintf('Run 1: %d captures, with a position: A %d, D %d\n', numel(C)/2, sum(sA & hasP), sum(sD & hasP));
fprintf('Median error: A %.0f mm, D %.0f mm\n', median([C(sA & hasP).err]), median([C(sD & hasP).err]));

cB = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19; 0.49 0.18 0.56];

% ================= Fig. 1: room map, error of every point (signals A and D) =================
cm = ylgnbu(64);
cmaxM = max([C(hasP).err]);
sgl = 'AD'; nmS = {'A (burst)', 'D (m-sequence)'};
f1 = figure('Color', 'w', 'Position', [80 80 900 430]);
pxR = [0.115 0.505]; ax = zeros(1, 2);
for s = 1:2
    sel = find([C.sig] == sgl(s) & ~[C.floor]);
    medS = median([C(sel(~isnan([C(sel).err]))).err]);
    ax(s) = axes('Position', [pxR(s) 0.15 0.35 0.68]); hold on; box on; grid on
    plot(B2([1 2 4 3 1],1), B2([1 2 4 3 1],2), ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2);
    plot(B2(:,1), B2(:,2), 's', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 9);
    for b = 1:4
        text(B2(b,1) + 0.17*sign(B2(b,1) - 1.3), B2(b,2) + 0.15*sign(B2(b,2) - 1.3), sprintf('B%d', b), ...
             'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Tag', 'barLabel', 'FontSize', 9);
    end
    plot(P0(1), P0(2), 'd', 'Color', [0 0.5 0], 'MarkerFaceColor', [0 0.5 0], 'MarkerSize', 8);
    TT = unique(vertcat(C(sel).tt), 'rows');
    for k = 1:size(TT, 1)
        rk = sel(all(abs(vertcat(C(sel).tt) - TT(k,:)) < 1e-6, 2));   % captures of this point
        ek = [C(rk).err]; okk = ~isnan(ek);
        for r = rk(okk)                                % line from the true point to every estimate
            plot([C(r).tt(1) C(r).p(1)], [C(r).tt(2) C(r).p(2)], '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1);
        end
        plot(TT(k,1), TT(k,2), 'k+', 'MarkerSize', 10, 'LineWidth', 1.5);
        if any(okk)
            PE = vertcat(C(rk(okk)).p);
            scatter(PE(:,1), PE(:,2), 60, ek(okk), 's', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
            str = sprintf('%.0f', mean(ek(okk)));
        else
            str = 'no pos.';
        end
        text(TT(k,1) + 0.12, TT(k,2) - 0.10, str, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
             'Tag', 'barLabel', 'FontSize', 9, 'FontWeight', 'bold');
    end
    colormap(cm); caxis([0 cmaxM]);
    axis equal; xlim([-0.35 3.0]); ylim([-0.35 3.0]);
    set(gca, 'XTick', 0:0.5:2.5, 'YTick', 0:0.5:2.5);
    xlabel('x (m)');
    if s == 1, ylabel('y (m)'); else, set(gca, 'YTickLabel', {}); end
    title(sprintf('(%c) Signal %s, median %.0f mm', 'a' + s - 1, nmS{s}, medS), 'FontWeight', 'normal');
end
cb = colorbar(ax(2), 'EastOutside');
set(ax(2), 'Position', [pxR(2) 0.15 0.35 0.68]);
set(cb, 'Position', [0.87 0.15 0.025 0.68]);
ylabel(cb, 'position error (mm)');
save_big(f1, fullfile(outDir, 'fig_room_map.png'));

% ================= Fig. 2: envelope method (M1) and matched filter (M6) at one beacon =================
q = load(fullfile(folder, ['S9_sigA_' exKey '.mat']), 'raw');
x = double(q.raw(:, exBurst, exBeacon)); x = x(:);
[t1, ~, e1, n1] = arr_m1(x, fs);
[t6, ~, e6, n6, thr6] = arr_m6(x, fs);
tt = (0:numel(x)-1)'/fs*1e3;
i2 = round(2e-3*fs);
[pk1, k1] = max(e1(i2:end)/n1); k1 = k1 + i2 - 1;
[pk6, k6] = max(e6(i2:end)/n6); k6 = k6 + i2 - 1;
yTop = 1.3*max(pk6, 10);
f2 = figure('Color', 'w', 'Position', [80 80 900 500]);
subplot(2, 1, 1); hold on; grid on; box on
plot(tt, e1/n1, '-', 'Color', [0.30 0.30 0.30], 'LineWidth', 1.2);
plot(tt([1 end]), [8 8], 'k--', 'LineWidth', 1.3);
text(tt(k1), max(pk1, 8) + 0.6, sprintf('peak %.1f x noise', pk1), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
     'Tag', 'barLabel', 'FontSize', 10, 'FontWeight', 'bold');
xlim([2 8]); ylim([0 yTop]); ylabel('signal / noise');
legend({'envelope', 'detection limit (8 x noise)'}, 'Location', 'northwest');
if isnan(t1), msg = 'not detected'; else, msg = sprintf('detected at %.2f ms', 1e3*t1); end
title(sprintf('(a) Envelope method M1: %s', msg), 'FontWeight', 'normal');
subplot(2, 1, 2); hold on; grid on; box on
plot(tt, e6/n6, '-', 'Color', [0.85 0.20 0.10], 'LineWidth', 1.5);
plot(tt([1 end]), [1 1]*thr6/n6, 'k--', 'LineWidth', 1.3);
if ~isnan(t6)
    plot(1e3*t6*[1 1], [0 yTop], 'b-', 'LineWidth', 1.5);
    text(1e3*t6 - 0.05, 0.85*yTop, sprintf('arrival %.2f ms', 1e3*t6), 'HorizontalAlignment', 'right', ...
         'Color', 'b', 'Tag', 'barLabel', 'FontSize', 10, 'FontWeight', 'bold');
end
text(tt(k6) + 0.08, pk6, sprintf('peak %.0f x noise', pk6), 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
     'Tag', 'barLabel', 'FontSize', 10, 'FontWeight', 'bold');
xlim([2 8]); ylim([0 yTop]);
xlabel('time after the transmit trigger (ms)'); ylabel('signal / noise');
legend({'matched filter output', 'detection limit'}, 'Location', 'northwest');
if isnan(t6), msg = 'not detected'; else, msg = 'detected'; end
title(sprintf('(b) Matched filter M6: %s', msg), 'FontWeight', 'normal');
fprintf('Fig. 2: capture %s, beacon %d, burst %d, true distance %.2f m\n', exKey, exBeacon, exBurst, ...
        dist(B2(exBeacon,:), C(find(strcmp({C.key}, exKey) & sA, 1)).tt, zTable));
save_big(f2, fullfile(outDir, 'fig_room_m1_m6.png'));

% ================= Fig. 3: ranging error with signal A against signal D, repeatability against accuracy =================
xa = []; xd = []; bb = []; spr = []; aer = []; sb = [];
for i = find(~[C.floor])
    ok = ~isnan(C(i).rerr);
    spr = [spr; C(i).spr(ok)']; aer = [aer; abs(C(i).rerr(ok))']; sb = [sb; find(ok)']; %#ok<AGROW>
    if C(i).sig ~= 'A', continue; end
    j = find(strcmp({C.key}, C(i).key) & sD, 1);
    if isempty(j), continue; end
    ok = ~isnan(C(i).rerr) & ~isnan(C(j).rerr);
    xa = [xa; C(i).rerr(ok)']; xd = [xd; C(j).rerr(ok)']; bb = [bb; find(ok)']; %#ok<AGROW>
end
rr = corrcoef(xa, xd); dif = xd - xa;
fprintf('Fig. 3: %d beacon distances, correlation %.3f, difference D - A: mean %.1f mm, std %.1f mm, spread of A %.0f mm\n', ...
        numel(xa), rr(1,2), mean(dif), std(dif), std(xa));
fprintf('        burst-to-burst spread: median %.1f mm (90 %% below %.1f mm), |ranging error|: median %.0f mm\n', ...
        median(spr), prctile_(spr, 90), median(aer));
f3 = figure('Color', 'w', 'Position', [80 80 900 470]);
% (a) signal A against signal D
subplot(1, 2, 1); hold on; grid on; box on
L = 50*ceil(1.1*max(abs([xa; xd]))/50);
plot([-L L], [-L L], 'k-', 'LineWidth', 1.2, 'HandleVisibility', 'off');
for b = 1:4
    k = bb == b;
    plot(xa(k), xd(k), 'o', 'Color', cB(b,:), 'MarkerFaceColor', cB(b,:), 'MarkerSize', 7);
end
axis equal; xlim([-L L]); ylim([-L L]);
xlabel('error, signal A (mm)'); ylabel('error, signal D (mm)');
legend({'B1', 'B2', 'B3', 'B4'}, 'Location', 'northwest');
title(sprintf('(a) Ranging error, r = %.3f', rr(1,2)), 'FontWeight', 'normal');
% (b) repeatability against accuracy
subplot(1, 2, 2); hold on; grid on; box on
vals = {spr, aer};
for g = 1:2
    v = vals{g};
    for b = 1:4
        k = sb == b; jx = g + 0.28*(rand(sum(k), 1) - 0.5);
        plot(jx, max(v(k), 0.1), 'o', 'Color', cB(b,:), 'MarkerFaceColor', cB(b,:), 'MarkerSize', 6, ...
             'HandleVisibility', 'off');
    end
    md = median(v);
    plot(g + [-0.25 0.25], [md md], 'k-', 'LineWidth', 2.5, 'HandleVisibility', 'off');
    text(g + 0.3, md, sprintf('%.1f mm', md), 'VerticalAlignment', 'middle', 'Tag', 'barLabel', 'FontSize', 10, ...
         'FontWeight', 'bold');
end
set(gca, 'YScale', 'log', 'XTick', [1 2], 'XTickLabel', {'burst spread', 'ranging error'});
xlim([0.5 2.7]); ylim([0.1 1000]);
set(gca, 'YTick', [0.1 1 10 100 1000], 'YTickLabel', {'0.1', '1', '10', '100', '1000'});
ylabel('distance (mm)');
title('(b) Repeatability vs accuracy', 'FontWeight', 'normal');
save_big(f3, fullfile(outDir, 'fig_room_ranging_A_vs_D.png'));
fprintf('Saved fig_room_map.png, fig_room_m1_m6.png, fig_room_ranging_A_vs_D.png in %s\n', outDir);


% =========================== functions ===========================
function [T, Ts] = arrivals(raw, fs)
% M6 arrival of every beacon: median of the bursts (NaN if fewer than half detected)
% and the spread of the single bursts (robust standard deviation, s)
  [~, N, nb] = size(raw); Tb = nan(N, nb);
  for b = 1:nb
    for k = 1:N, Tb(k,b) = arr_m6(double(raw(:,k,b)), fs); end
  end
  T = nan(1, nb); Ts = nan(1, nb);
  for b = 1:nb
    ok = ~isnan(Tb(:,b));
    if sum(ok) >= N/2
      T(b) = median(Tb(ok,b));  Ts(b) = 1.4826*median(abs(Tb(ok,b) - T(b)));
    end
  end
end

function [t, snr, env, nz] = arr_m1(x, fs)     % M1: envelope, 30 % of the maximum
  x = x(:); n = numel(x); i1 = round(0.4e-3*fs); i2 = round(2.0e-3*fs);
  y = x - mean(x(i1:i2)); nz = std(y(i1:i2));
  h = zeros(n,1); h(1) = 1; h(2:n/2) = 2; h(n/2+1) = 1;
  env = movmean(abs(ifft(fft(y).*h)), 13);
  pk = max(env(i2:end)); snr = 20*log10(pk/max(nz, eps)); t = NaN;
  if pk < max(8*nz, 8), return; end
  j = find(env(i2:end) > 0.3*pk, 1) + i2 - 1;
  if isempty(j) || j <= 1, return; end
  e0 = env(j-1); e1 = env(j);
  t = ((j - 1) + (0.3*pk - e0)/max(e1 - e0, eps))/fs;
end

function [t, snr, env, nzr, thr] = arr_m6(x, fs)     % M6: 40 kHz matched filter, first arrival
  x = double(x(:)); n = numel(x); L = round(0.6e-3*fs); m = (0:L-1)';
  tp = sin(2*pi*40e3*m/fs) .* (0.5 - 0.5*cos(2*pi*m/(L-1))); tp = tp/norm(tp);
  h = zeros(n,1); h(1) = 1; h(2:n/2) = 2; h(n/2+1) = 1;
  i1 = round(0.4e-3*fs); i2 = round(2.0e-3*fs);
  y = x - mean(x(i1:i2));
  env = abs(ifft(fft(filter(flipud(tp), 1, y)).*h));
  nzw = env(i1+L:i2); thr = mean(nzw) + 8*std(nzw); nzr = sqrt(mean(nzw.^2));
  snr = 20*log10(max(env(i2:end))/nzr); t = NaN; j = i2;
  while j < n
    jj = find(env(j:end) > thr, 1); if isempty(jj), return; end
    j = j + jj - 1; k = j;
    while k < n && env(k+1) >= env(k), k = k + 1; end     % first local maximum
    if env(k) > 1.3*thr                                   % real arrival, not a noise spike
      j50 = find(env(1:k) < 0.5*env(k), 1, 'last') + 1;
      if isempty(j50) || j50 < 2, j50 = max(j, 2); end
      e0 = env(j50-1); e1 = env(j50);
      t = ((j50 - 1) + (0.5*env(k) - e0)/max(e1 - e0, eps))/fs;
      return
    end
    j = k + L;
  end
end

function cm = ylgnbu(n)
  a = [255 255 217; 199 233 180; 127 205 187; 65 182 196; 29 145 192; 34 94 168; 12 44 132]/255;
  cm = interp1(linspace(0, 1, size(a,1)), a, linspace(0, 1, n));
end


function v = prctile_(x, p)
  x = sort(x(~isnan(x))); n = numel(x);
  v = interp1((0:n-1)/(n-1)*100, x, p);
end

function p = trilat(B2, z, d, p)       % Gauss-Newton, beacons z above the transmitter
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
