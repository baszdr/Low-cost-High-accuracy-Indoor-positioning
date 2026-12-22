% Section 4.9: room session S9, positions and errors with the envelope method and the matched filter (M6)
clear; close all

% ---------------- settings ----------------
folder  = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'ips_data', 'sec4_9_S9_room_20261207');   % session folder
B2      = [ 0.00 0.00;                 % beacon x, y (m): least-squares fit of the
            2.52 0.00;                 % 6 tape distances between the plumb marks
           -0.01 2.65;
            2.67 2.60];
hB      = 1.55;     % beacon microphone height above the floor (m)
hTxF    = 0.08;     % transmitter face above the floor when it stands ON THE FLOOR (m)
zTable  = 0.775;    % beacon height above the transmitter face when ON THE TABLE (m)
%  (the live script used P0z = 0 and tz = 0, i.e. assumed the floor for every point)
P0      = [1.25 1.25];                % run-1 calibration point (transmitter on the table)
temp    = 22;  c = 331.3 + 0.606*temp; % speed of sound (m/s)
fs      = 500e3;                      % sample rate of the firmware used (500 kS/s)
useRun2 = false;    % run 2: calibration not at P0 + transmitter repaired -> excluded

% Label corrections / exclusions decided from the session log - NOT from the error size.
% {file key, corrected true [x y] (NaN = exclude), reason}
fix = {
 'x125_y050_r2', [1.25 0.25], 'typed [1.25 0.5]; same spot as the next point [1.25 0.25]';
 'x020_y125',    [2.00 1.25], 'typed [0.2 1.25]; typo for [2 1.25] (identical result)';
 'x025_y250',    NaN,         'excluded: true position not known';
};
% ------------------------------------------

dist = @(P, z) sqrt(sum((B2 - P).^2, 2) + z^2);
zFloor = hB - hTxF;

% start of run 2 = time of its first capture: the centre point [1.25 1.25], which was never
% measured as a point in run 1 (the run-2 calibration came after it)
t2 = datetime(9999,1,1);
for s = 'AD'
    fn = fullfile(folder, ['S9_sig' s '_x125_y125.mat']);
    if isfile(fn), q = load(fn, 't_capture'); t2 = min(t2, q.t_capture); end
end

% ---------------- calibration (run 1, centre, on the table) ----------------
off = struct();
for s = 'AD'
    q = load(fullfile(folder, ['S9_sig' s '_calib.mat']), 'raw');
    for m = [1 6]
        [T, snr, nv] = arrivals(q.raw, fs, m);
        fprintf('Calibration %s M%d: valid %s  SNR %s dB\n', s, m, mat2str(nv'), mat2str(round(snr')));
        if any(isnan(T)), warning('Calibration %s M%d is missing a beacon', s, m); end
        off.(sprintf('%s%d', s, m)) = T - dist(P0, zTable)/c;
    end
end

% ---------------- all captures ----------------
files = dir(fullfile(folder, 'S9_sig*.mat'));
R = struct('key',{},'run',{},'sig',{},'method',{},'xt',{},'yt',{},'xe',{},'ye',{}, ...
           'err_mm',{},'nbeac',{},'prec_mm',{},'snr',{},'note',{},'status',{});
for f = 1:numel(files)
    nm = erase(files(f).name, '.mat');
    if contains(nm, 'calib'), continue; end
    q = load(fullfile(folder, files(f).name));
    s = char(q.signal); key = erase(nm, ['S9_sig' s '_']);
    tt = q.tag(:)'; status = "ok";
    k = find(strcmp(fix(:,1), key));
    if ~isempty(k)
        if any(isnan(fix{k,2})), status = string(fix{k,3}); else, tt = fix{k,2}; end
    end
    run = 1 + (q.t_capture >= t2);
    if run == 2 && ~useRun2, status = "excluded: run 2 (calibration not at P0, transmitter repaired)"; end
    note = string(q.note);
    if contains(lower(note), 'floor'), z = zFloor; else, z = zTable; end
    for m = [1 6]
        r = struct('key',key,'run',run,'sig',s,'method',m,'xt',tt(1),'yt',tt(2),'xe',NaN,'ye',NaN, ...
                   'err_mm',NaN,'nbeac',0,'prec_mm',NaN,'snr',nan(1,4),'note',note,'status',status);
        if status == "ok"
            [T, snr, ~, Tb] = arrivals(q.raw, fs, m);
            o = off.(sprintf('%s%d', s, m)); ok = ~isnan(T);
            r.snr = round(snr'); r.nbeac = sum(ok);
            if sum(ok) < 3
                r.status = "no position: fewer than 3 beacons";
            else
                d = c*(T - o);
                p = trilat(B2(ok,:), z, d(ok), P0);
                r.xe = p(1); r.ye = p(2); r.err_mm = 1e3*norm(p - tt);
                % precision: spread of the single-burst positions
                P = nan(size(Tb,1), 2);
                for b = 1:size(Tb,1)
                    okb = ok & ~isnan(Tb(b,:))';
                    if sum(okb) >= 3
                        P(b,:) = trilat(B2(okb,:), z, c*(Tb(b,okb)' - o(okb)), p);
                    end
                end
                P = P(all(~isnan(P),2),:);
                r.prec_mm = 1e3*sqrt(mean(sum((P - mean(P,1)).^2, 2)));
            end
        end
        R(end+1) = r; %#ok<SAGROW>
    end
end

% ---------------- print all captures ----------------
fprintf('\n%-14s %3s %3s %3s %13s %15s %8s %5s %7s  %s\n', 'capture','run','sig','M', ...
        'true (m)','estimate (m)','err mm','beac','prec mm','status / note');
for r = R
    fprintf('%-14s %3d %3s %3d  (%4.2f,%4.2f)  (%6.3f,%6.3f) %8.1f %5d %7.1f  %s | %s\n', ...
        r.key, r.run, r.sig, r.method, r.xt, r.yt, r.xe, r.ye, r.err_mm, r.nbeac, r.prec_mm, r.status, r.note);
end

% ---------------- summary ----------------
fprintf('\nSummary (captures with status ok and a position)\n');
fprintf('%-4s %-3s %10s %8s %8s %8s %8s %18s\n','sig','M','positions','median','mean','RMSE','max','precision (median)');
st = [R.status]; used = ~startsWith(st, "excluded");
for s = 'AD'
    for m = [1 6]
        e = [R.err_mm]; pr = [R.prec_mm];
        att = [R.sig] == s & [R.method] == m & used;            % captures that were processed
        sel = att & ~isnan(e);                                   % ... that gave a position
        if ~any(sel)
            fprintf('%-4s M%-2d %4d of %-3d   no position at any point (fewer than 3 beacons)\n', s, m, 0, sum(att));
            continue
        end
        e = e(sel); pr = pr(sel);
        fprintf('%-4s M%-2d %4d of %-3d %8.1f %8.1f %8.1f %8.1f %15.1f mm\n', s, m, numel(e), sum(att), ...
                median(e), mean(e), sqrt(mean(e.^2)), max(e), median(pr, 'omitnan'));
    end
end
writetable(struct2table(R), fullfile(folder, 'room_results.csv'));

% ---------------- figure 1: room map, M6, signals A and D ----------------
figure('Color','w','Position',[100 100 600 560]); hold on; grid on; axis equal; box on
plot(B2(:,1), B2(:,2), 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
text(B2(:,1)+0.06, B2(:,2)+0.08, {'B1','B2','B3','B4'});
plot(B2([1 2 4 3 1],1), B2([1 2 4 3 1],2), 'k:');
SA = R([R.sig] == 'A' & [R.method] == 6 & ~isnan([R.err_mm]));
SD = R([R.sig] == 'D' & [R.method] == 6 & ~isnan([R.err_mm]));
for r = SA, plot([r.xt r.xe], [r.yt r.ye], 'r-'); end
for r = SD, plot([r.xt r.xe], [r.yt r.ye], 'b-'); end
h1 = plot([SA.xt], [SA.yt], 'k+', 'MarkerSize', 11, 'LineWidth', 1.5);
h2 = plot([SA.xe], [SA.ye], 'ro', 'MarkerSize', 6, 'LineWidth', 1.2);
h3 = plot([SD.xe], [SD.ye], 'b^', 'MarkerSize', 6, 'LineWidth', 1.2);
h4 = plot(P0(1), P0(2), 'd', 'Color', [0 0.5 0], 'MarkerFaceColor', [0 0.5 0]);
title(sprintf('Room test, M6: median error A %.0f mm, D %.0f mm', median([SA.err_mm]), median([SD.err_mm])));
xlabel('x (m)'); ylabel('y (m)'); xlim([-0.3 3.0]); ylim([-0.3 2.95]);
legend([h1 h2 h3 h4], {'true position','estimate, signal A','estimate, signal D','calibration point'}, ...
       'Location', 'southoutside', 'NumColumns', 2);
save_big(gcf, fullfile(folder, 'room_map.png'));

% ---------------- figure 2: beacons detected per capture, M1 vs M6 (signal A) ----------------
sel6 = find([R.sig] == 'A' & [R.method] == 6 & ~startsWith([R.status], "excluded"));
nb = zeros(numel(sel6), 2); lbl = cell(numel(sel6), 1);
for i = 1:numel(sel6)
    r6 = R(sel6(i));
    k1 = find(strcmp({R.key}, r6.key) & [R.sig] == 'A' & [R.method] == 1, 1);
    nb(i,:) = [R(k1).nbeac r6.nbeac];
    lbl{i} = sprintf('(%.2f, %.2f)', r6.xt, r6.yt);
    if contains(lower(r6.note), 'floor'), lbl{i} = [lbl{i} ' floor']; end
end
[~, o] = sortrows([[R(sel6).xt]' [R(sel6).yt]']); nb = nb(o,:); lbl = lbl(o);
figure('Color','w','Position',[100 100 900 360]);
bar(nb); hold on; grid on
yline(3, 'k--', '3 beacons needed for a position', 'LabelHorizontalAlignment', 'left');
set(gca, 'XTick', 1:numel(lbl), 'XTickLabel', lbl, 'XTickLabelRotation', 30, 'YTick', 0:4);
ylim([0 4.6]); ylabel('beacons detected');
legend({'M1 envelope','M6 matched filter'}, 'Location', 'northeastoutside');
title('Room test, signal A: beacons detected per capture (true position on the axis)');
save_big(gcf, fullfile(folder, 'room_beacons.png'));
disp('Saved room_results.csv, room_map.png and room_beacons.png in the session folder.');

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
