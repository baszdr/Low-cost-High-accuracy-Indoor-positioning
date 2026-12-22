function mdl = build_ips_model()
%BUILD_IPS_MODEL  Builds the Simulink model ips_ultrasound_model.slx and saves the Fig. 3.9 pictures.

FS   = 26;          % font size of the block names and block text (26 = about 11-12 pt on A4)
FONT = 'Arial';     % font of the diagram
mdl  = 'ips_ultrasound_model';
if bdIsLoaded(mdl), close_system(mdl, 0); end
if exist([mdl '.slx'], 'file'), delete([mdl '.slx']); end
new_system(mdl);
open_system(mdl);

% Default variables so the model can be opened and compiled on its own
P = ips_default_params();
F = ips_filters(P);
[tx, ~] = ips_make_waveform('burst', P);
P.tx_dur = numel(tx)/P.fsim;
S = ips_scene(P, F, P.D_cal_pos, 1, true);
ips_assign(P, F, tx, S, 'base');

%% Top level (about 870 x 430 units)
hTx = add_block('simulink/Sources/From Workspace', [mdl '/' sprintf('Transmit\nsignal')], ...
    'VariableName', 'txData', 'SampleTime', 'Ts_sim', 'Interpolate', 'off', ...
    'OutputAfterFinalValue', 'Setting to zero', 'Position', [20 180 150 225]);
hT = add_block('simulink/Discrete/Discrete Transfer Fcn', [mdl '/' sprintf('MA40S4S\ntransducer')], ...
    'Numerator', 'bT', 'Denominator', 'aT', 'SampleTime', 'Ts_sim', ...
    'Position', [210 165 360 240]);
connect(mdl, hTx, 1, hT, 1);

for k = 1:4
    y = 20 + (k-1)*105;
    sub = sprintf('%s/Beacon %d', mdl, k);
    hB = add_block('simulink/Ports & Subsystems/Subsystem', sub, 'Position', [450 y 660 y+65]);
    build_beacon(sub, k, FS, FONT);
    connect(mdl, hT, 1, hB, 1);
    hW = add_block('simulink/Sinks/To Workspace', sprintf('%s/rx%d', mdl, k), ...
        'VariableName', sprintf('rx%d', k), 'SaveFormat', 'Array', ...
        'SampleTime', 'Ts_adc', 'Position', [720 y+12 850 y+53], 'ShowName', 'off');
    connect(mdl, hB, 1, hW, 1);
end

%% Big bold text in every block (top level and inside the beacons)
style_blocks(mdl, FS, FONT);

%% Solver: fixed-step discrete, multi-rate (fsim and fs_adc)
set_param(mdl, 'SolverType', 'Fixed-step', 'Solver', 'FixedStepDiscrete', ...
    'FixedStep', 'Ts_sim', 'StartTime', '0', 'StopTime', 'Tstop', ...
    'EnableMultiTasking', 'off', 'AutoInsertRateTranBlk', 'on', ...
    'SaveTime', 'off', 'SaveOutput', 'off', 'SignalLogging', 'off', ...
    'ReturnWorkspaceOutputs', 'on');

save_system(mdl);
fprintf('Model %s.slx created.\n', mdl);
try
    export_model_figures(mdl);          % pictures for Fig. 3.10
catch e
    fprintf('Pictures not saved (%s). Run export_model_figures yourself.\n', e.message);
end
end

function build_beacon(sub, k, FS, FONT)
% Beacon k: two paths (direct + reflection) + noise -> amplifier -> bias -> ADC.
% Row 1 (top): paths, sum, amplifier.  Row 2 (bottom): bias and ADC.  About 940 x 680 units.
hIn  = get_param([sub '/In1'],  'Handle');
hOut = get_param([sub '/Out1'], 'Handle');
delete_line(sub, 'In1/1', 'Out1/1');
set_param(hIn,  'Name', 'sound',   'Position', [20 150 60 180]);
set_param(hOut, 'Name', 'adc_out', 'Position', [880 555 920 585]);

B = @(lib, name, varargin) add_block(lib, [sub '/' sprintf(name)], varargin{:});
% direct path
hnD = B('simulink/Sources/Constant', 'Direct delay (samples)', 'Value', sprintf('nD(%d)', k), ...
    'Position', [90 85 190 125], 'ShowName', 'off');
hDd = B('simulink/Discrete/Delay', 'Direct\npath delay', 'DelayLengthSource', 'Input port', ...
    'DelayLengthUpperLimit', 'maxDelay', 'InitialCondition', '0', 'Position', [240 40 340 130]);
hDg = B('simulink/Math Operations/Gain', 'Direct\npath gain', 'Gain', sprintf('gD(%d)', k), ...
    'Position', [400 55 520 115]);
% reflection path
hnR = B('simulink/Sources/Constant', 'Reflection delay (samples)', 'Value', sprintf('nR(%d)', k), ...
    'Position', [90 255 190 295], 'ShowName', 'off');
hRd = B('simulink/Discrete/Delay', 'Reflection\ndelay', 'DelayLengthSource', 'Input port', ...
    'DelayLengthUpperLimit', 'maxDelay', 'InitialCondition', '0', 'Position', [240 210 340 300]);
hRg = B('simulink/Math Operations/Gain', 'Reflection\ngain', 'Gain', sprintf('gR(%d)', k), ...
    'Position', [400 225 520 285]);
% noise, sum, amplifier
hN = B('simulink/Sources/From Workspace', 'Microphone\nnoise', 'VariableName', sprintf('noise%d', k), ...
    'SampleTime', 'Ts_sim', 'Interpolate', 'off', 'OutputAfterFinalValue', 'Setting to zero', ...
    'Position', [380 370 520 415]);
hS = B('simulink/Math Operations/Sum', 'Sum', 'Inputs', '+++', 'IconShape', 'rectangular', ...
    'Position', [590 50 630 430], 'ShowName', 'off');
hA = B('simulink/Discrete/Discrete Transfer Fcn', 'Amplifier\nTLV365', 'Numerator', 'bB', ...
    'Denominator', 'aB', 'SampleTime', 'Ts_sim', 'Position', [690 200 840 280]);
% bias and ADC (second row)
hV = B('simulink/Sources/Constant', 'Bias\n1.65 V', 'Value', 'Vbias', 'Position', [90 570 190 610]);
hAb = B('simulink/Math Operations/Sum', 'Add\nbias', 'Inputs', '++', 'IconShape', 'rectangular', ...
    'Position', [240 530 280 610]);
hZ = B('simulink/Discrete/Zero-Order Hold', 'ADC sample\nand hold', 'SampleTime', 'Ts_adc', ...
    'Position', [340 535 460 605]);
hSat = B('simulink/Discontinuities/Saturation', 'ADC range\n0-3.3 V', 'UpperLimit', 'Vref', ...
    'LowerLimit', '0', 'Position', [520 535 640 605]);
hQ = B('simulink/Discontinuities/Quantizer', 'ADC\n12-bit', 'QuantizationInterval', 'LSB', ...
    'Position', [700 535 820 605]);

connect(sub, hIn, 1, hDd, 1);   connect(sub, hnD, 1, hDd, 2);
connect(sub, hIn, 1, hRd, 1);   connect(sub, hnR, 1, hRd, 2);
connect(sub, hDd, 1, hDg, 1);   connect(sub, hRd, 1, hRg, 1);
connect(sub, hDg, 1, hS, 1);    connect(sub, hRg, 1, hS, 2);    connect(sub, hN, 1, hS, 3);
connect(sub, hS, 1, hA, 1);
connect(sub, hA, 1, hAb, 1);    connect(sub, hV, 1, hAb, 2);
connect(sub, hAb, 1, hZ, 1);    connect(sub, hZ, 1, hSat, 1);
connect(sub, hSat, 1, hQ, 1);   connect(sub, hQ, 1, hOut, 1);
end

function connect(sys, hA, pA, hB, pB)
% line from output port pA of block hA to input port pB of block hB
a = get_param(hA, 'PortHandles');  b = get_param(hB, 'PortHandles');
add_line(sys, a.Outport(pA), b.Inport(pB), 'autorouting', 'on');
end

function style_blocks(sys, FS, FONT)
% big bold font for every block name and block text
b = find_system(sys, 'LookUnderMasks', 'none', 'FollowLinks', 'off', 'Type', 'Block');
for k = 1:numel(b)
    try
        set_param(b{k}, 'FontName', FONT, 'FontSize', FS, 'FontWeight', 'bold');
    catch
    end
end
end
