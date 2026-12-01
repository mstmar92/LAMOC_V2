function root = LAMOC_Root()
% LAMOC_Root
% Returns the folder that contains the LAMOC code. All data and result
% paths are built relative to this folder, so the package can be moved
% without editing any path.

    root = fileparts(mfilename('fullpath'));
end
