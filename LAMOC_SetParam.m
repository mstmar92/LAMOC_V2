function Params = LAMOC_SetParam(Params, path, value)
% LAMOC_SetParam
% Sets a (possibly nested) parameter given as a dotted path, e.g.
%   Params = LAMOC_SetParam(Params, 'Mut.GOPruneThreshold', 0.05);
% Used by the sensitivity analysis. An unknown path raises an error so a
% typo cannot silently leave a parameter unchanged.

    parts = strsplit(path, '.');

    % Check that the full path exists before setting it
    s = Params;
    for k = 1:numel(parts)
        if ~isstruct(s) || ~isfield(s, parts{k})
            error('Unknown parameter path: %s', path);
        end
        s = s.(parts{k});
    end

    Params = setfield(Params, parts{:}, value); %#ok<SFLD>
end
