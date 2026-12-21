function [t, scimat, iterInfo] = elastix_read_reg_output(outdir)
% ELASTIX_READ_REG_OUTPUT  Read output of registration computed with
% elastix.
%
% [T, SCIMAT, ITERINFO] = ELASTIX_READ_REG_OUTPUT(OUTDIR)
%
%   OUTDIR is a string with the path to the output directory created by
%   elastix.
%
%   T is a struct with the contents of the parameter transform file
%   (OUTDIR/TransformParameters.0.txt). See elastix for details.
%
%   SCIMAT is a struct containing the image and metadata that results from
%   the elastix registration (e.g. OUTDIR/result.0.png,
%   OUTDIR/result.0.mha, OUTDIR/result.0.jpg). See "help scimat" for
%   details on the SCIMAt format.
%
%   ITERINFO is a struct with the details of the elastix optimization
%   (OUTDIR/IterationInfo.0.R<level>.txt). Its fields ItNr, Metric,
%   StepSize, Gradient and Time describe the first (coarsest) resolution
%   level, R0, as in earlier versions of this function, so that code that
%   compares ITERINFO.Metric(end) between registrations keeps its results;
%   ITERINFO.Level{L} has the same fields for each level (Level{end} is the
%   finest level, the one that produced the result), and ITERINFO.LevelIndex
%   the level numbers (0 = coarsest). See elastix for details.
%
% See also: elastix, blockface_find_frame_shifts.

% Author: Ramon Casero <rcasero@gmail.com>
% Copyright © 2014-2015 University of Oxford
% Version: 0.3.0
% 
% University of Oxford means the Chancellor, Masters and Scholars of
% the University of Oxford, having an administrative office at
% Wellington Square, Oxford OX1 2JD, UK. 
%
% This file is part of Gerardus.
%
% This program is free software: you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation, either version 3 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details. The offer of this
% program under the terms of the License is subject to the License
% being interpreted in accordance with English Law and subject to any
% action against the University of Oxford being under the jurisdiction
% of the English Courts.
%
% You should have received a copy of the GNU General Public License
% along with this program.  If not, see <http://www.gnu.org/licenses/>.

% check arguments
narginchk(1, 1);
nargoutchk(0, 3);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% TransformParameters.0.txt

t = elastix_read_file2param([outdir filesep 'TransformParameters.0.txt']);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% result.0.png
%% result.0.tif, result.0.dcm
%% result.0.mha

% read result image
if (nargout > 1)
    
    % the result file can be in many different formats
    resultfile = dir([outdir filesep 'result.0.' t.ResultImageFormat]);
    
    if (isempty(resultfile))
        error(['No image result file: ' outdir filesep 'result.0.' t.ResultImageFormat])
    end
    
    % read the image
    scimat = scimat_load([outdir filesep resultfile.name]);
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% IterationInfo.0.R<level>.txt
%
% elastix writes one file per resolution level, from R0 (the coarsest
% level) to the finest level, which produces the result. The fields of
% iterInfo describe R0, as before (iterInfo.Metric(end) is the last metric
% value of the coarsest level); all levels are kept in iterInfo.Level{:},
% so the final value of the metric is iterInfo.Level{end}.Metric(end), and
% the level numbers in iterInfo.LevelIndex

% read optimization info file
if (nargout > 2)
    
    iterfiles = dir([outdir filesep 'IterationInfo.0.R*.txt']);
    if (isempty(iterfiles))
        error(['No iteration info file: ' outdir filesep 'IterationInfo.0.R*.txt'])
    end
    % numeric sort, so that R10 comes after R9
    lev = zeros(1, numel(iterfiles));
    for L = 1:numel(iterfiles)
        lev(L) = sscanf(iterfiles(L).name, 'IterationInfo.0.R%d.txt');
    end
    [lev, idx] = sort(lev);
    iterfiles = iterfiles(idx);
    
    levels = cell(1, numel(iterfiles));
    for L = 1:numel(iterfiles)
        levels{L} = read_iteration_info([outdir filesep iterfiles(L).name], ...
            iterfiles(L).bytes);
    end

    iterInfo = levels{1};            % R0, the coarsest level: as in earlier versions
    iterInfo.Level = levels;
    iterInfo.LevelIndex = lev;

end

end

%% read_iteration_info()
%
% read one IterationInfo file. The columns depend on the optimizer and on
% the number of metrics (e.g. "1:ItNr 2:Metric 3a:Time 3b:StepSize
% 4:||Gradient|| Time[ms]" for AdaptiveStochasticGradientDescent with one
% metric; ConjugateGradient and QuasiNewtonLBFGS write "1a:SrchDirNr
% 1b:LineItNr" before "2:Metric"), so all fields are found by their names
% in the header line, or else taken from columns 1 to 5
function lv = read_iteration_info(filename, nbytes)

lv = struct('ItNr', [], 'Metric', [], 'StepSize', [], 'Gradient', [], 'Time', []);

% if the file is empty
if (nbytes == 0)
    return
end

% column names
fid = fopen(filename, 'r');
if (fid == -1)
    error(['Cannot open file: ' filename])
end
header = fgetl(fid);
row1 = fgetl(fid);
while (ischar(row1) && isempty(strtrim(row1)))
    row1 = fgetl(fid);               % blank lines before the first row
end
fclose(fid);
names = regexp(strtrim(header), '\t', 'split');

% a file with the header line only (no iterations)
if (~ischar(row1) || isempty(strtrim(row1)))
    return
end

% read the table
table = dlmread(filename, '\t', 1, 0);

% create struct
lv.ItNr = table(:, find_column(names, 'ItNr', 1));
lv.Metric = table(:, find_column(names, 'Metric', 2));
lv.StepSize = table(:, find_column(names, 'StepSize', 3));
lv.Gradient = table(:, find_column(names, 'Gradient', 4));
lv.Time = table(:, find_column(names, 'Time[ms]', 5));

end

% index of the column named LABEL (ignoring a number prefix such as "3b:"
% and the bars of "||Gradient||"), else of the first column whose name
% contains LABEL, else DEFAULT. With several metrics, elastix writes the
% columns of each metric ("4:||Gradient0||", "4:||Gradient1||") before the
% total ("4:||Gradient||"), so an exact name must win over a partial one
function idx = find_column(names, label, default)

bare = strrep(regexprep(names, '^\d+[a-z]?:', ''), '||', '');
idx = find(strcmp(bare, label), 1);
if (isempty(idx))
    idx = find(~cellfun(@isempty, strfind(names, label)), 1);
end
if (isempty(idx))
    idx = default;
end

end
