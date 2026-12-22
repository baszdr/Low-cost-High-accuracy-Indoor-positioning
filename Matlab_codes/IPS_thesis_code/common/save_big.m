% save_big(f, 'name.png'): saves a figure 17 cm wide with big text and lines, PNG 600 dpi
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
