% Section 4.9.4: room session S9, measured against true distances, nominal / tape / self-calibrated beacon positions
clear; close all

folder  = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'ips_data', 'sec4_9_S9_room_20261207');
Btape   = [ 0.00 0.00;  2.52 0.00; -0.01 2.65;  2.67 2.60];
Bnom    = [ 0.00 0.00;  2.52 0.00;  0.00 2.65;  2.52 2.65];
hB = 1.55; hTxF = 0.08; zTable = 0.775; zFloor = hB - hTxF;
P0 = [1.25 1.25]; temp = 22; c = 331.3 + 0.606*temp; fs = 500e3;
fix = {
 'x125_y050_r2', [1.25 0.25];
 'x020_y125',    [2.00 1.25];
 'x025_y250',    NaN;
};

% start of run 2 (excluded: calibration not at P0, transmitter repaired)
t2 = datetime(9999,1,1);
for s = 'AD'
    fn = fullfile(folder, ['S9_sig' s '_x125_y125.mat']);
    if isfile(fn), q = load(fn, 't_capture'); t2 = min(t2, q.t_capture); end
end

% calibration arrival times (M6) at the centre, per signal
Tc = struct();
for s = 'AD'
    q = load(fullfile(folder, ['S9_sig' s '_calib.mat']), 'raw');
    Tc.(s) = arrivals(q.raw, fs, 6);
end

% captures that give a position (run 1, at least 3 beacons, M6)
C = struct('key',{},'sig',{},'tt',{},'z',{},'T',{});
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
    if q.t_capture >= t2, continue; end
    if contains(lower(string(q.note)), 'floor'), z = zFloor; else, z = zTable; end
    T = arrivals(q.raw, fs, 6);
    if sum(~isnan(T)) < 3, continue; end
    C(end+1) = struct('key',key,'sig',s,'tt',tt,'z',z,'T',T); %#ok<SAGROW>
end
fprintf('%d captures with at least 3 beacons (run 1, M6)\n', numel(C));

% ================= part 1: real lengths =================
fprintf('\nReal lengths: measured minus true distance (mm), tape geometry, M6\n');
fprintf('%-14s %3s %13s | %-27s | %s\n', 'capture', 'sig', 'true (m)', 'true distance B1..B4 (m)', 'error B1..B4 (mm)');
E = nan(numel(C), 4); Dt = nan(numel(C), 4);
for i = 1:numel(C)
    o  = Tc.(C(i).sig) - distf(Btape, P0, zTable)/c;
    dm = c*(C(i).T - o);
    Dt(i,:) = distf(Btape, C(i).tt, C(i).z)';
    E(i,:)  = 1e3*(dm - distf(Btape, C(i).tt, C(i).z))';
    fprintf('%-14s %3s  (%4.2f,%4.2f) | %5.2f %5.2f %5.2f %5.2f | %6.1f %6.1f %6.1f %6.1f\n', ...
        C(i).key, C(i).sig, C(i).tt, Dt(i,:), E(i,:));
end
fprintf('\nPer beacon (all captures, A and D together)\n');
fprintf('%-6s %4s %12s %10s %12s %14s\n', 'beacon', 'n', 'bias (mm)', 'std (mm)', 'max |e| (mm)', 'dist range (m)');
for b = 1:4
    e = E(:,b); ok = ~isnan(e);
    fprintf('B%-5d %4d %12.1f %10.1f %12.1f %8.2f-%4.2f\n', b, sum(ok), mean(e(ok)), std(e(ok)), max(abs(e(ok))), min(Dt(ok,b)), max(Dt(ok,b)));
end
T1 = array2table([E Dt], 'VariableNames', {'err_B1','err_B2','err_B3','err_B4','d_B1','d_B2','d_B3','d_B4'});
T1.key = {C.key}'; T1.sig = [C.sig]';
writetable(T1, fullfile(folder, 'room_lengths.csv'));

% ================= part 2: geometry comparison =================
% self-calibration: beacon positions that best explain the measured time differences
% (distance(true point) - distance(calibration point) = c*(T - Tc)), 8 parameters
opts = optimset('MaxFunEvals', 40000, 'MaxIter', 8000, 'TolX', 1e-6, 'TolFun', 1e-12, 'Display', 'off');
g0 = [Btape(:,1); Btape(:,2)];
gAll = fminsearch(@(g) selfcost(g, C, Tc, P0, zTable, c), g0, opts);
Gall = [gAll(1:4) gAll(5:8)];

pid = arrayfun(@(x) sprintf('%d_%d', round(100*x.tt(1)), round(100*x.tt(2))), C, 'UniformOutput', false);
upid = unique(pid);
eNom = poserr(Bnom, C, Tc, P0, zTable, c);
eTape = poserr(Btape, C, Tc, P0, zTable, c);
eAll = poserr(Gall, C, Tc, P0, zTable, c);
eLopo = nan(numel(C), 1);
for u = 1:numel(upid)
    out = strcmp(pid, upid{u});
    g = fminsearch(@(g) selfcost(g, C(~out), Tc, P0, zTable, c), g0, opts);
    eLopo(out) = poserr([g(1:4) g(5:8)], C(out), Tc, P0, zTable, c);
end

fprintf('\nPosition error with different beacon geometries (M6, mm)\n');
fprintf('%-34s | %-26s | %-26s\n', 'geometry', 'signal A: median / RMSE / max', 'signal D: median / RMSE / max');
rows = {'nominal rectangle 2.52 x 2.65 m', eNom; 'tape measurement (fit)', eTape; ...
        'self-calibration, leave-one-point-out', eLopo; 'self-calibration, in-sample (optimistic)', eAll};
sa = [C.sig] == 'A'; sd = [C.sig] == 'D';
for r = 1:size(rows,1)
    e = rows{r,2};
    fprintf('%-34s | n=%2d %6.0f / %5.0f / %5.0f | n=%2d %6.0f / %5.0f / %5.0f\n', rows{r,1}, ...
        sum(sa & ~isnan(e')), median(e(sa)), sqrt(mean(e(sa).^2)), max(e(sa)), ...
        sum(sd & ~isnan(e')), median(e(sd)), sqrt(mean(e(sd).^2)), max(e(sd)));
end
fprintf('\nFitted beacon positions (in-sample), m, compared with the tape fit:\n');
disp(table((1:4)', Btape(:,1), Btape(:,2), Gall(:,1), Gall(:,2), 'VariableNames', {'beacon','x_tape','y_tape','x_fit','y_fit'}));
fprintf(['Note: the in-sample fit uses the points it is evaluated on, so it is an optimistic bound.\n' ...
         'Only the leave-one-point-out row is an honest estimate of what self-calibration gives.\n']);

% ---------- figure: ranging error per beacon at each position (signal A, repeats averaged) ----------
% Signal D gives the same errors within a few mm, so one signal is enough.
sel = find([C.sig] == 'A');
[upos, ~, ic] = unique(round(100*vertcat(C(sel).tt)), 'rows');
Em = nan(size(upos,1), 4);
for k = 1:size(upos,1)
    Em(k,:) = mean(E(sel(ic == k), :), 1, 'omitnan');
end
lbl = arrayfun(@(i) sprintf('(%.2f, %.2f)', upos(i,1)/100, upos(i,2)/100), 1:size(upos,1), 'UniformOutput', false);
figure('Color','w','Position',[100 100 900 400]);
bar(Em); hold on; grid on; box on
yline(0, 'k-');
set(gca, 'XTick', 1:numel(lbl), 'XTickLabel', lbl, 'XTickLabelRotation', 30);
ylabel('measured - true distance (mm)'); xlabel('true transmitter position (m)');
legend({'B1','B2','B3','B4'}, 'Location', 'northeastoutside');
title('Room test, signal A: ranging error per beacon (M6, tape geometry; missing bar = beacon not detected)');
save_big(gcf, fullfile(folder, 'room_lengths.png'));
% ---------- two position maps: nominal beacon places and tape-measured beacon places ----------
[eNom, pNom]   = poserr(Bnom,   C, Tc, P0, zTable, c);
[eTape, pTape] = poserr(Btape,  C, Tc, P0, zTable, c);
drawmap(Bnom,  pNom,  eNom,  C, P0, 'Nominal beacon places (ideal rectangle 2.52 x 2.65 m)', fullfile(folder, 'room_map_nominal.png'));
drawmap(Btape, pTape, eTape, C, P0, 'Measured beacon places (tape, least-squares fit)',       fullfile(folder, 'room_map_tape.png'));
disp('Saved room_lengths.csv, room_lengths.png, room_map_nominal.png and room_map_tape.png in the session folder.');

% ================= helper functions =================
function drawmap(G, P, e, C, P0, ttl, fn)
  sa = find([C.sig] == 'A'); sd = find([C.sig] == 'D');
  figure('Color','w','Position',[100 100 600 580]); hold on; grid on; axis equal; box on
  plot(G(:,1), G(:,2), 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
  text(G(:,1)+0.06, G(:,2)+0.08, {'B1','B2','B3','B4'});
  plot(G([1 2 4 3 1],1), G([1 2 4 3 1],2), 'k:');
  for i = sa, plot([C(i).tt(1) P(i,1)], [C(i).tt(2) P(i,2)], 'r-'); end
  for i = sd, plot([C(i).tt(1) P(i,1)], [C(i).tt(2) P(i,2)], 'b-'); end
  TT = vertcat(C(sa).tt);
  h1 = plot(TT(:,1), TT(:,2), 'k+', 'MarkerSize', 11, 'LineWidth', 1.5);
  h2 = plot(P(sa,1), P(sa,2), 'ro', 'MarkerSize', 6, 'LineWidth', 1.2);
  h3 = plot(P(sd,1), P(sd,2), 'b^', 'MarkerSize', 6, 'LineWidth', 1.2);
  h4 = plot(P0(1), P0(2), 'd', 'Color', [0 0.5 0], 'MarkerFaceColor', [0 0.5 0]);
  title(sprintf('%s\nmedian error A %.0f mm, D %.0f mm', ttl, median(e(sa)), median(e(sd))), 'FontWeight', 'normal');
  xlabel('x (m)'); ylabel('y (m)'); xlim([-0.3 3.3]); ylim([-0.3 3.2]);
  legend([h1 h2 h3 h4], {'true position','estimate, signal A','estimate, signal D','calibration point'}, ...
         'Location', 'southoutside', 'NumColumns', 2);
  save_big(gcf, fn);
end

function d = distf(G, P, z)
  d = sqrt(sum((G - P).^2, 2) + z^2);
end

function [e, P] = poserr(G, C, Tc, P0, zTable, c)
  e = nan(numel(C), 1); P = nan(numel(C), 2);
  for i = 1:numel(C)
    o  = Tc.(C(i).sig) - distf(G, P0, zTable)/c;
    ok = ~isnan(C(i).T);
    d  = c*(C(i).T - o);
    p  = trilat(G(ok,:), C(i).z, d(ok), P0);
    e(i) = 1e3*norm(p - C(i).tt); P(i,:) = p;
  end
end

function J = selfcost(g, C, Tc, P0, zTable, c)
  G = [g(1:4) g(5:8)]; J = 0;
  for i = 1:numel(C)
    ok = ~isnan(C(i).T);
    r  = distf(G, C(i).tt, C(i).z) - distf(G, P0, zTable) - c*(C(i).T - Tc.(C(i).sig));
    J  = J + sum(r(ok).^2);
  end
end

% ================= functions =================
function [T, snr, nv, Tb] = arrivals(raw, fs, method)
  [~, N, nb] = size(raw); Tb = nan(N, nb); S = nan(N, nb);
  for b = 1:nb
    for k = 1:N
      x = double(raw(:,k,b)); x = x(:);
      if method == 1, [Tb(k,b), S(k,b)] = arr_m1(x, fs);
      else,           [Tb(k,b), S(k,b)] = arr_m6(x, fs); end
    end
  end
  nv = sum(~isnan(Tb), 1)';
  T  = median(Tb, 1, 'omitnan')'; T(nv < N/2) = NaN;
  snr = median(S, 1)';
end

function [t, snr] = arr_m1(x, fs)     % M1: envelope, 30 % of the maximum
  n = numel(x); i1 = round(0.4e-3*fs); i2 = round(2.0e-3*fs);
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

function [t, snr] = arr_m6(x, fs)     % M6: 40 kHz matched filter, first arrival
  n = numel(x); L = round(0.6e-3*fs); m = (0:L-1)';
  tp = sin(2*pi*40e3*m/fs) .* (0.5 - 0.5*cos(2*pi*m/(L-1))); tp = tp/norm(tp);
  h = zeros(n,1); h(1) = 1; h(2:n/2) = 2; h(n/2+1) = 1;
  i1 = round(0.4e-3*fs); i2 = round(2.0e-3*fs);
  y = x - mean(x(i1:i2));
  env = abs(ifft(fft(filter(flipud(tp), 1, y)).*h));
  nzw = env(i1+L:i2); thr = mean(nzw) + 8*std(nzw);
  snr = 20*log10(max(env(i2:end))/sqrt(mean(nzw.^2))); t = NaN; j = i2;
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

% save the figure 17 cm wide with big text and lines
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
