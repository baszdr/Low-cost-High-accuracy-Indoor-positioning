% Fig. 2.1 (Section 2.2.1): a) speed of sound against air temperature; b) ranging error caused by a temperature error
clear; clc; close all;

%% Settings (change only here)
FS = 12;                 % font size in pt at FINAL size in the thesis
W  = 14.6;               % figure width, cm = RTU text width (was 16 cm: too wide)
H  = 7.5;                % figure height, cm
FN = 'Times New Roman';
NAME = 'fig_2_1_speed_of_sound';   % file name without extension

% Folder for the pictures. Leave '' to use a folder "thesis_figures" next to this script,
% or write the full path of another folder
OUT_DIR = '';

%% Constants (dry air)
gamma = 1.4;             % ratio of specific heats Cp/Cv
R     = 8.314;           % universal gas constant, J/(mol*K)
M     = 0.02897;         % molar mass of dry air, kg/mol

%% a) Speed of sound versus temperature
T       = 0:0.5:40;                          % air temperature, degC
cExact  = sqrt(gamma*R*(T + 273.15)/M);      % Formula (2.3), T in kelvin
cLinear = 331.3 + 0.606*T;                   % Formula (2.4), T in degC
T0 = 20;                                     % room temperature, degC
c0 = 331.3 + 0.606*T0;                       % about 343 m/s

%% b) Ranging error from a temperature error dT
d  = linspace(0, 10, 200);                   % distance, m
dT = [0.5 1 2];                              % temperature error, degC

%% Figure
f  = figure('Units', 'centimeters', 'Position', [2 2 W H], 'Color', 'w');
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
blue = [0.12 0.31 0.61];  red = [0.75 0.31 0.30];  grey = [0.45 0.45 0.45];

% ---- panel a ----
ax1 = nexttile(tl); hold(ax1, 'on'); box(ax1, 'on'); grid(ax1, 'on');
plot(ax1, T, cExact,  '-',  'Color', blue, 'LineWidth', 1.8);
plot(ax1, T, cLinear, '--', 'Color', red,  'LineWidth', 1.8);
plot(ax1, T0, c0, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7, 'HandleVisibility', 'off');
text(ax1, T0 + 1.5, c0 - 2, sprintf('%.0f m/s at %d °C', c0, T0), 'FontSize', FS - 1);
xlabel(ax1, 'Air temperature, °C');
ylabel(ax1, 'Speed of sound, m/s');
xlim(ax1, [0 40]); xticks(ax1, 0:10:40);
ylim(ax1, [330 360]);                        % less empty space than 330-375
legend(ax1, {'Ideal-gas formula', 'Linear approximation'}, ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', FS - 1);
text(ax1, 0.97, 0.07, 'a)', 'Units', 'normalized', ...
    'HorizontalAlignment', 'right', 'FontSize', FS, 'FontWeight', 'bold');

% ---- panel b ----
ax2 = nexttile(tl); hold(ax2, 'on'); box(ax2, 'on'); grid(ax2, 'on');
cols = [grey; blue; red];
for k = 1:numel(dT)
    err = d*0.606*dT(k)/c0*100;              % ranging error, cm
    plot(ax2, d, err, 'Color', cols(k,:), 'LineWidth', 1.8, ...
        'DisplayName', sprintf('%g °C', dT(k)));
end
e10 = 10*0.606*1/c0*100;                     % 1 degC error at 10 m, cm
plot(ax2, 10, e10, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7, 'HandleVisibility', 'off');
text(ax2, 9.7, e10 + 0.3, sprintf('%.2f cm', e10), 'FontSize', FS - 1, ...
    'HorizontalAlignment', 'right');         % label above-left of the dot
xlabel(ax2, 'Distance, m');
ylabel(ax2, 'Ranging error, cm');
xlim(ax2, [0 10]); xticks(ax2, 0:2:10);
ylim(ax2, [0 4]);                            % less empty space than 0-6.5
lgd = legend(ax2, 'Location', 'northwest', 'Box', 'off', 'FontSize', FS - 1);
title(lgd, 'Temperature error', 'FontWeight', 'normal');
text(ax2, 0.97, 0.07, 'b)', 'Units', 'normalized', ...
    'HorizontalAlignment', 'right', 'FontSize', FS, 'FontWeight', 'bold');

% ---- one font for everything ----
set([ax1 ax2], 'FontName', FN, 'FontSize', FS, 'LineWidth', 0.7);
set(findall(f, 'Type', 'text'), 'FontName', FN);
set(findall(f, 'Type', 'legend'), 'FontName', FN);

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
fprintf('c at %d degC: Formula (2.3) %.1f m/s, Formula (2.4) %.1f m/s\n', ...
    T0, sqrt(gamma*R*(T0 + 273.15)/M), c0);
fprintf('1 degC error at 10 m: %.2f cm\n', e10);
info = imfinfo(pngFile);
fprintf('Saved: %s\n  %d x %d pixels = %.1f x %.1f cm at 600 dpi (insert at 100 %%)\n', ...
    pngFile, info.Width, info.Height, info.Width/600*2.54, info.Height/600*2.54);
