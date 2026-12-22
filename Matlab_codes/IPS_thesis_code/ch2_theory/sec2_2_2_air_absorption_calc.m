% Section 2.2.2: air absorption of sound against frequency (ISO 9613-1) and its value at 40 kHz
clear; clc; close all;

%% Settings
FS = 12;  W = 16;  H = 8;  FN = 'Times New Roman';
SHOWTITLE = false;       % true = title inside the picture (thesis uses a caption instead)
Tc = 20;                 % air temperature, degC
pa = 101.325;            % ambient pressure, kPa
RH = [30 50 70];         % relative humidity, %
f  = linspace(10e3, 100e3, 400);   % frequency, Hz
if SHOWTITLE, H = 9; end

%% ISO 9613-1 absorption coefficient, dB/m
alpha = @(f, Tc, hr) iso9613(f, Tc, hr, pa);

%% Figure
fig = figure('Units', 'centimeters', 'Position', [2 2 W H], 'Color', 'w');
ax  = axes(fig); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
blue = [0.12 0.31 0.61];  red = [0.75 0.31 0.30];  grey = [0.45 0.45 0.45];
cols = [grey; blue; red];
for k = 1:numel(RH)
    plot(ax, f/1e3, alpha(f, Tc, RH(k)), 'Color', cols(k,:), 'LineWidth', 1.8, ...
        'DisplayName', sprintf('%d %%', RH(k)));
end
a40 = alpha(40e3, Tc, 50);                   % value used in the text
plot(ax, 40, a40, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6, 'HandleVisibility', 'off');
xline(ax, 40, '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
text(ax, 42, a40 - 0.45, sprintf('%.1f dB/m at 40 kHz', a40), 'FontSize', FS, ...
    'VerticalAlignment', 'top');
xlabel(ax, 'Frequency, kHz');
ylabel(ax, 'Absorption coefficient, dB/m');
xlim(ax, [10 100]); xticks(ax, 10:10:100);
ylim(ax, [0 4.5]);
lgd = legend(ax, 'Location', 'northwest', 'Box', 'off', 'FontSize', FS);
title(lgd, 'Relative humidity', 'FontWeight', 'normal');
if SHOWTITLE
    title(ax, 'Atmospheric absorption of sound in air (ISO 9613-1), 20 °C', ...
        'FontWeight', 'normal', 'FontSize', FS);
end
set(ax, 'FontName', FN, 'FontSize', FS, 'LineWidth', 0.8);
set(findall(fig, 'Type', 'text'), 'FontName', FN);

exportgraphics(fig, 'fig_absorption.png', 'Resolution', 300);
if ispc
    exportgraphics(fig, 'fig_absorption.emf', 'ContentType', 'vector');
end
fprintf('Absorption at 40 kHz, %d degC, 50 %% RH: %.3f dB/m\n', Tc, a40);
fprintf('3 m path: %.2f dB\n', 3*a40);

%% ---- local function (keep at the end of the file) ----
function a = iso9613(f, Tc, hr, pa)
% ISO 9613-1 pure-tone absorption, dB/m. f in Hz, Tc in degC, hr in %, pa in kPa.
    T   = Tc + 273.15;  T0 = 293.15;  T01 = 273.16;  pr = 101.325;
    C   = -6.8346*(T01/T)^1.261 + 4.6151;
    h   = hr * 10^C / (pa/pr);                          % water-vapour molar conc., %
    frO = (pa/pr) * (24 + 4.04e4*h*(0.02 + h)/(0.391 + h));            % oxygen relaxation, Hz
    frN = (pa/pr) * (T/T0)^-0.5 * (9 + 280*h*exp(-4.170*((T/T0)^(-1/3) - 1)));  % nitrogen, Hz
    a   = 8.686 * f.^2 .* ( 1.84e-11 * (pa/pr)^-1 * (T/T0)^0.5 ...
        + (T/T0)^-2.5 .* ( 0.01275*exp(-2239.1/T) ./ (frO + f.^2/frO) ...
                         + 0.1068 *exp(-3352/T)   ./ (frN + f.^2/frN) ) );
end