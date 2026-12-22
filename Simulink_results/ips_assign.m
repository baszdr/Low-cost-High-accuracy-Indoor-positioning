function in = ips_assign(P, F, tx, S, target)
%IPS_ASSIGN  Passes the model variables to the base workspace or to a Simulink.SimulationInput.

v.txData   = [(0:numel(tx)-1)'/P.fsim, tx(:)];
v.Ts_sim   = 1/P.fsim;
v.Ts_adc   = 1/P.fs_adc;
v.Tstop    = S.Tstop;
v.bT = F.bT; v.aT = F.aT; v.bB = F.bB; v.aB = F.aB;
v.nD = S.nD; v.gD = S.gD; v.nR = S.nR; v.gR = S.gR;
v.maxDelay = P.maxDelay;
% microphone noise (white, at the simulation rate), one record per beacon
nS = ceil(S.Tstop*P.fsim) + 2;
tt = (0:nS-1)'/P.fsim;
rs = RandStream('mt19937ar', 'Seed', S.seeds(1));
for k = 1:numel(S.nD)
    v.(sprintf('noise%d', k)) = [tt, sqrt(S.noiseVar)*randn(rs, nS, 1)];
end
v.Vbias    = P.Vbias;
v.Vref     = P.Vref;
v.LSB      = P.Vref / 2^P.nbits;

names = fieldnames(v);
if ischar(target) && strcmp(target, 'base')
    for i = 1:numel(names), assignin('base', names{i}, v.(names{i})); end
    in = [];
else
    in = target;
    for i = 1:numel(names), in = in.setVariable(names{i}, v.(names{i})); end
end
end
