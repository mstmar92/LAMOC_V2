function labels = LAMOC_NormalizeLabels(raw)
% LAMOC_NormalizeLabels
% Converts protein labels stored as char, cell, nested cell or string into
% an N x 1 upper-case string array, so labels from different files can be
% compared directly.

    if iscell(raw)
        labels = strings(numel(raw), 1);
        for i = 1:numel(raw)
            val = raw{i};
            if iscell(val)
                val = val{1};
            end
            labels(i) = string(val);
        end
    elseif ischar(raw)
        labels = string(cellstr(raw));
    else
        labels = string(raw);
    end

    labels = upper(strtrim(labels(:)));
end
