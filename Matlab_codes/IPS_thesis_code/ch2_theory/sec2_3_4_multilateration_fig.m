% Fig. 2.2 (Section 2.3.4): multilateration with three beacons, noise bands and the least-squares estimate
clear; clc; close all;

%% Settings (change only here)
FS = 12;                 % font size of axes, pt
FSL = 11;                % font size of the legend, pt (RTU minimum readable 10 pt)
W  = 10;                 % figure width, cm (about 70 % of the 14.6 cm text width)
H  = 10.5;               % figure height, cm (legend below the plot)
FN = 'Times New Roman';
NAME = 'fig_2_3_multilateration';
OUT_DIR = '';            % '' = folder "thesis_figures" next to this script

%% Geometry (metres)
B = [0 0; 1 0; 0 1];             % beacon positions B1, B2, B3
P = [0.40 0.55];                 % true tag position
e = [0.05 -0.04 0.03];           % range errors caused by noise (exaggerated for clarity)
sigma = 0.06;                    % noise band shown around each circle, m

dTrue = sqrt(sum((B - P).^2, 2))';   % true distances
r = dTrue + e;                       % measured distances r_i

%% Position estimate: Gauss-Newton least squares
x = [0.5 0.5];                       % start point (centre of the area)
for it = 1:20
    dx = x(1) - B(:,1);  dy = x(2) - B(:,2);
    rho = sqrt(dx.^2 + dy.^2);       % distances from the current estimate
    J = [dx./rho, dy./rho];          % Jacobian
    res = r' - rho;                  % residuals
    step = (J' * J) \ (J' * res);
    x = x + step';
    if norm(step) < 1e-9, break; end
end
Pest = x;

%% Crossing area: points inside all three noise bands
xg = linspace(-0.2, 1.2, 701);
yg = linspace(-0.2, 1.2, 701);
[X, Y] = meshgrid(xg, yg);
mask = true(size(X));
for i = 1:3
    Di = sqrt((X - B(i,1)).^2 + (Y - B(i,2)).^2);
    mask = mask & abs(Di - r(i)) <= sigma;
end

%% Figure
f  = figure('Units', 'centimeters', 'Position', [2 2 W H], 'Color', 'w');
ax = axes('Parent', f); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
cols = [0.12 0.31 0.61; 0.75 0.31 0.30; 0.20 0.55 0.30];   % blue, red, green
areaCol = [0.95 0.80 0.30];
th = linspace(0, 2*pi, 400);

% crossing area (filled)
C = contourc(xg, yg, double(mask), [0.5 0.5]);
k = 1; hArea = [];
while k < size(C, 2)
    n = C(2, k);
    h = fill(ax, C(1, k+1:k+n), C(2, k+1:k+n), areaCol, 'EdgeColor', [0.75 0.55 0.10], 'LineWidth', 0.8);
    if isempty(hArea), hArea = h; end
    k = k + n + 1;
end

% noise bands (dotted) and measured distance circles (solid)
for i = 1:3
    for s = [-1 1]
        plot(ax, B(i,1) + (r(i) + s*sigma)*cos(th), B(i,2) + (r(i) + s*sigma)*sin(th), ':', ...
            'Color', cols(i,:), 'LineWidth', 0.8);
    end
    plot(ax, B(i,1) + r(i)*cos(th), B(i,2) + r(i)*sin(th), '-', 'Color', cols(i,:), 'LineWidth', 1.8);
end

% distance lines r_i from each beacon towards the estimate
for i = 1:3
    u = (Pest - B(i,:)) / norm(Pest - B(i,:));     % unit vector beacon -> estimate
    E = B(i,:) + r(i)*u;                           % point on the circle
    plot(ax, [B(i,1) E(1)], [B(i,2) E(2)], '--', 'Color', cols(i,:), 'LineWidth', 1.0);
    m = B(i,:) + 0.5*r(i)*u;  nrm = [-u(2) u(1)];  % middle of the line and its normal
    text(ax, m(1) + 0.07*nrm(1), m(2) + 0.07*nrm(2), sprintf('r_%d', i), ...
        'Color', cols(i,:), 'FontSize', FS, 'HorizontalAlignment', 'center');
end

% beacons, true position, estimate
for i = 1:3
    plot(ax, B(i,1), B(i,2), 's', 'MarkerSize', 8, 'MarkerFaceColor', cols(i,:), 'MarkerEdgeColor', 'k');
end
lblOff = [-0.11 -0.11; 0.11 -0.11; -0.11 0.11];
for i = 1:3
    text(ax, B(i,1) + lblOff(i,1), B(i,2) + lblOff(i,2), sprintf('B_%d', i), ...
        'FontSize', FS, 'HorizontalAlignment', 'center');
end
hTrue = plot(ax, P(1), P(2), 'kx', 'MarkerSize', 9, 'LineWidth', 2.0);
hEst  = plot(ax, Pest(1), Pest(2), 'ko', 'MarkerSize', 7, 'MarkerFaceColor', 'k');

% legend entries drawn in black so they stand for all three beacons
hB = plot(ax, NaN, NaN, 's', 'MarkerSize', 8, 'MarkerFaceColor', [0.6 0.6 0.6], 'MarkerEdgeColor', 'k');
hC = plot(ax, NaN, NaN, 'k-',  'LineWidth', 1.8);
hN = plot(ax, NaN, NaN, 'k:',  'LineWidth', 0.8);

axis(ax, 'equal');
xlim(ax, [-0.2 1.2]); ylim(ax, [-0.2 1.2]);
xticks(ax, 0:0.25:1); yticks(ax, 0:0.25:1);
xlabel(ax, 'x, m'); ylabel(ax, 'y, m');
set(ax, 'FontName', FN, 'FontSize', FS, 'LineWidth', 0.7);

lgd = legend(ax, [hB hC hN hArea hEst hTrue], ...
    {'Beacon', 'Distance circle r_i', 'Noise band \pm\sigma', 'Crossing area', ...
     'Estimated position', 'True position'}, ...
    'Location', 'southoutside', 'NumColumns', 2, 'Box', 'off', 'FontSize', FSL);
set(findall(f, 'Type', 'text'), 'FontName', FN);
set(lgd, 'FontName', FN);

%% Save to the folder
if isempty(OUT_DIR)
    scriptDir = fileparts(mfilename('fullpath'));
    if isempty(scriptDir), scriptDir = pwd; end
    OUT_DIR = fullfile(scriptDir, 'thesis_figures');
end
if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end
pngFile = fullfile(OUT_DIR, [NAME '.png']);
exportgraphics(f, pngFile, 'Resolution', 600, 'BackgroundColor', 'white');
if ispc
    exportgraphics(f, fullfile(OUT_DIR, [NAME '.emf']), 'ContentType', 'vector');
end

%% Numbers for the text
fprintf('True position (%.2f, %.2f) m, estimate (%.3f, %.3f) m, error %.1f mm\n', ...
    P, Pest, 1000*norm(Pest - P));
fprintf('Measured distances r1..r3 = %.3f, %.3f, %.3f m (true %.3f, %.3f, %.3f m)\n', r, dTrue);
info = imfinfo(pngFile);
fprintf('Saved: %s\n  %.1f x %.1f cm at 600 dpi (insert at 100 %%, centred)\n', ...
    pngFile, info.Width/600*2.54, info.Height/600*2.54);
