function rawTable = gazeDataToTable(gazePath, screen_width, screen_height)
%GAZEDATATOTABLE Convert Tobii SDK GazeData (.mat) to a tidy table.
%
%   rawTable = gazeDataToTable(gazePath)
%   rawTable = gazeDataToTable(gazePath, screen_width, screen_height)
%
%   One row per sample. Gaze coordinates are converted from normalized
%   display coordinates to pixels. Timestamps are kept raw (microseconds)
%   and also provided as seconds from the first sample ('t').
%
%   Columns:
%     sub_id, exp_id            subject / block-movie identifiers (string)
%     L_x, L_y, R_x, R_y        per-eye gaze position (pixels)
%     x, y                      binocular mean gaze position (pixels)
%     pupil_L, pupil_R, pupil   pupil diameter (mm)
%     validity_L, validity_R    per-eye validity (1 = valid)
%     validity                  1 only if BOTH eyes valid
%     timestamp                 raw SystemTimeStamp (microseconds)
%     t                         time from first sample (seconds)
%     distance_L, distance_R, distance   eye-to-gaze-point distance (mm)

if nargin < 2, screen_width  = 1920; end   % laptop screen default
if nargin < 3, screen_height = 1080; end

S = load(gazePath);
GazeData = S.GazeData;
GazeData = GazeData(:);                    % ensure column
n = numel(GazeData);

% ---- Identifiers from the file name --------------------------------------
[~, filename, ~] = fileparts(gazePath);
tok = regexp(filename, 'block_\d+_movie_\d+', 'match', 'once');
if isempty(tok)
    warning('gazeDataToTable:expId', ...
        'Could not parse block/movie from "%s". Using full filename.', filename);
    tok = filename;
end
exp_id = repmat(string(tok), n, 1);

parts  = strsplit(filename, '_');
sub_id = repmat(string(parts{1}), n, 1);

% ---- Vectorized extraction (no per-row table writes) ----------------------
L   = [GazeData.LeftEye];
R   = [GazeData.RightEye];
Lgp = [L.GazePoint];   Rgp = [R.GazePoint];
Lgo = [L.GazeOrigin];  Rgo = [R.GazeOrigin];
Lpu = [L.Pupil];       Rpu = [R.Pupil];

% Normalized display coords -> pixels. reshape is robust to row/col vectors.
Loda = reshape([Lgp.OnDisplayArea], 2, []).';
Roda = reshape([Rgp.OnDisplayArea], 2, []).';
L_x = Loda(:,1) * screen_width;    L_y = Loda(:,2) * screen_height;
R_x = Roda(:,1) * screen_width;    R_y = Roda(:,2) * screen_height;

% Binocular average (uses whichever eye is available)
x = mean([L_x, R_x], 2, 'omitnan');
y = mean([L_y, R_y], 2, 'omitnan');

% Pupil (mm)
pupil_L = [Lpu.Diameter].';
pupil_R = [Rpu.Diameter].';
pupil   = mean([pupil_L, pupil_R], 2, 'omitnan');

% Eye-to-gaze-point distance (mm), per eye then combined
LgpU = reshape([Lgp.InUserCoordinateSystem], 3, []).';
RgpU = reshape([Rgp.InUserCoordinateSystem], 3, []).';
LgoU = reshape([Lgo.InUserCoordinateSystem], 3, []).';
RgoU = reshape([Rgo.InUserCoordinateSystem], 3, []).';
distance_L = sqrt(sum((LgoU - LgpU).^2, 2));
distance_R = sqrt(sum((RgoU - RgpU).^2, 2));
distance   = mean([distance_L, distance_R], 2, 'omitnan');

% Validity (1 = valid). Combined flag requires both eyes valid.
Lval = [Lgp.Validity];  Rval = [Rgp.Validity];
validity_L = double([Lval.value]).';
validity_R = double([Rval.value]).';
validity   = min(validity_L, validity_R);

% Timestamps: raw microseconds + seconds from first sample
timestamp = double([GazeData.SystemTimeStamp]).';
t = (timestamp - timestamp(1)) / 1e6;

% ---- Sampling-rate sanity check -------------------------------------------
dt = diff(timestamp);
fs = 1e6 / median(dt);
if abs(fs - 120) > 5
    warning('gazeDataToTable:samplingRate', ...
        'Effective sampling rate is %.1f Hz (expected ~120 Hz).', fs);
end
nGaps = sum(dt > 1.5 * median(dt));
if nGaps > 0
    warning('gazeDataToTable:droppedSamples', ...
        '%d inter-sample gaps > 1.5x the median interval (dropped samples?).', nGaps);
end

% ---- Assemble table --------------------------------------------------------
rawTable = table(sub_id, exp_id, L_x, L_y, R_x, R_y, x, y, ...
    pupil_L, pupil_R, pupil, validity_L, validity_R, validity, ...
    timestamp, t, distance_L, distance_R, distance);

end
