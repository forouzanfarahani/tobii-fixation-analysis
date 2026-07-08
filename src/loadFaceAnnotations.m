function [frameMap, annoRes, nBoxes] = loadFaceAnnotations(csvPath)
%LOADFACEANNOTATIONS  Parse a VIA face-annotation CSV into a per-frame lookup.
%
%   [frameMap, annoRes, nBoxes] = loadFaceAnnotations(csvPath)
%
%   Reads a VGG Image Annotator (VIA) export where each row is one region
%   (face) with the frame in the filename ('frame_N.jpg', 0-based) and the box
%   in region_shape_attributes as JSON {"name":"rect","x":..,"y":..,
%   "width":..,"height":..}. Frames with no face appear as region_count=0 rows
%   (empty shape); multiple faces in a frame are multiple rows.
%
%   OUTPUTS
%     frameMap : containers.Map, key = frame number (double, 0-based),
%                value = Kx4 matrix of [x y w h] face boxes in MOVIE pixels
%                (empty 0x4 for annotated frames with no face).
%     annoRes  : [maxX maxY] max box extent -> the annotation image resolution,
%                used to check the boxes are in the movie's coordinate space.
%     nBoxes   : total number of face boxes parsed.

T = readtable(csvPath, 'Delimiter', ',', 'TextType', 'string');

% Frame number from the filename ('..frame_N..'), robust to extension/type.
if ~ismember('filename', T.Properties.VariableNames)
    error('loadFaceAnnotations:noFilename', ...
        'No "filename" column. Columns: %s', strjoin(T.Properties.VariableNames, ', '));
end
fnames = cellstr(string(T.filename));
frameNum = nan(numel(fnames), 1);
for i = 1:numel(fnames)
    m = regexp(fnames{i}, 'frame[_-]?(\d+)', 'tokens', 'once');
    if ~isempty(m), frameNum(i) = str2double(m{1}); end
end
if all(isnan(frameNum))
    error('loadFaceAnnotations:frameParse', ...
        ['Could not parse a frame number from filenames. Example: "%s". ' ...
         'Expected something like "frame_123.jpg".'], fnames{1});
end

frameMap = containers.Map('KeyType', 'double', 'ValueType', 'any');
annoRes  = [0 0];
nBoxes   = 0;

for i = 1:height(T)
    f = frameNum(i);
    if isnan(f), continue; end
    if ~isKey(frameMap, f), frameMap(f) = zeros(0,4); end

    sa = strtrim(T.region_shape_attributes(i));
    if strlength(sa) == 0 || sa == "{}", continue; end

    % class filter (keep faces only)
    ra = strtrim(T.region_attributes(i));
    if strlength(ra) > 0 && ra ~= "{}"
        a = jsondecode(char(ra));
        if isfield(a,'class') && ~strcmpi(a.class, 'face'), continue; end
    end

    d = jsondecode(char(sa));
    if ~all(isfield(d, {'x','y','width','height'})), continue; end

    box = [d.x d.y d.width d.height];
    frameMap(f) = [frameMap(f); box];
    annoRes = max(annoRes, [d.x + d.width, d.y + d.height]);
    nBoxes  = nBoxes + 1;
end

end
