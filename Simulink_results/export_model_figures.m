function export_model_figures(mdl, FS)
%EXPORT_MODEL_FIGURES  Saves the Simulink diagrams (Fig. 3.9 a, b) as PNG, SVG and EMF.
%   export_model_figures(mdl, FS): FS = font size of the blocks (optional)

if nargin < 1 || isempty(mdl), mdl = 'ips_ultrasound_model'; end
if ~bdIsLoaded(mdl), load_system(mdl); end
if nargin >= 2                                   % change the font of every block
    b = find_system(mdl, 'LookUnderMasks', 'none', 'FollowLinks', 'off', 'Type', 'Block');
    for k = 1:numel(b)
        try, set_param(b{k}, 'FontSize', FS, 'FontWeight', 'bold'); catch, end
    end
end

sysList = {mdl, 'fig_3_10a_model'; [mdl '/Beacon 1'], 'fig_3_10b_beacon'};
for k = 1:size(sysList, 1)
    sys = sysList{k,1};  fn = sysList{k,2};
    open_system(sys);                            % the diagram must be open to be printed
    try
        print(['-s' sys], '-dpng', '-r300', [fn '.png']);
    catch
        print(['-s' sys], '-dpng', [fn '.png']);  % older versions: no -r for diagrams
    end
    try, print(['-s' sys], '-dsvg', [fn '.svg']); catch, end
    if ispc, try, print(['-s' sys], '-dmeta', [fn '.emf']); catch, end, end
    fprintf('Saved %s.png\n', fn);
end
end
