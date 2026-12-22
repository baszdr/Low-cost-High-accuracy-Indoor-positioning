function [rx, S] = ips_run_once(P, F, tx, tagXY, seed, noiseOn)
%IPS_RUN_ONCE  One simulated measurement: four ADC records (P.engine = 'simulink' or 'matlab').
if nargin < 6, noiseOn = true; end
if isfield(P, 'engine') && strcmpi(P.engine, 'matlab')
    [rx, S] = ips_run_fast(P, F, tx, tagXY, seed, noiseOn);
    return
end
mdl = 'ips_ultrasound_model';
S  = ips_scene(P, F, tagXY, seed, noiseOn);
ips_assign(P, F, tx, S, 'base');        % variables in the base workspace
out = sim(mdl);                          % uses Fast Restart if it is switched on
n  = min([numel(out.rx1) numel(out.rx2) numel(out.rx3) numel(out.rx4)]);
rx = [out.rx1(1:n) out.rx2(1:n) out.rx3(1:n) out.rx4(1:n)];
end
