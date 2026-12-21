function sciout = transformix(t, scimat, opts)
% TRANSFORMIX  Matlab interface to the image warping program "transformix".
%
% TRANSFORMIX is a simple interface to the command line program
% "transformix"
%
%   http://elastix.isi.uu.nl/
%
% FILENAMEOUT = TRANSFORMIX(T, FILENAMEIN)
% IMOUT = TRANSFORMIX(T, IMIN)
% SCIOUT = TRANSFORMIX(T, SCIMAT)
%
%   T is a struct, or the path and name of a text file with the transform
%   parameters. Typically, this is the output of a call to elastix, the
%   registration program. See "help elastix" for details. If T is empty, no
%   transformation is applied to the input.
%
%   The input image can be provided either as a string with the path and
%   filename (FILENAMEIN), as an image array (IMIN) or as a scimat struct
%   (SCIMAT). The output will have the same format (i.e. a path to an
%   output file, an image array or a scimat struct). The input image can be
%   grayscale (1 channel) or colour RGB (3 channels). The input image can
%   have metadata (i.e. pixel size and offset) if provided in the image
%   file header (e.g. .mha/.mhd, .png, .tif formats) or in the scimat
%   struct (see "help scimat" for details).
%
%   FILENAMEOUT, IMOUT or SCIOUT is the output transformed image.
%   transformix writes it in the format that T.ResultImageFormat names,
%   and it is read back with scimat_load, so that format must be one that
%   scimat_load reads, e.g. mha or mhd (not nii or nrrd).
%
% ... = TRANSFORMIX(..., OPTS)
%
%   OPTS is a struct with options:
%
%     verbose: (def 0) 1 = show transformix output on screen.
%
%     outfile: path and filename to output image. If none is provided, a
%       random filename in the temp directory is created. This option is
%       ignored if the input/output images are given in array form. The
%       file is written with scimat_save, so it must have an extension that
%       scimat_save writes (e.g. .mha, not .mhd); the random file is a .mha
%       file when the transform has ResultImageFormat "mhd".
%
%     AutoDefaultPixelValue: (def false) If true, it overrides
%       t.DefaultPixelValue and estimates the typical colour of the image
%       to fill in newly created background pixels. Note that different
%       values are estimated per channel, so it works for coloured
%       backgrounds.
%
%   Errors: if the transformix program is not found on the system PATH,
%   the error identifier is 'transformix:notFound'. If transformix fails,
%   it is 'transformix:failed', and the message ('Transformation failed:
%   ...') quotes the lines of transformix.log that describe the problem.
%   The temporary files and folders created by this function are deleted
%   in both cases.
%
% See also: elastix, elastix_read_file2param, elastix_write_param2file,
% elastix_read_reg_output.

% Author: Ramon Casero <rcasero@gmail.com>
% Copyright © 2014-2015 University of Oxford
% Version: 0.3.1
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
narginchk(2, 3);
nargoutchk(0, 1);

% defaults
if (nargin < 3 || isempty(opts))
    opts = struct;
end
if (~isfield(opts, 'verbose') || isempty(opts.verbose))
    % capture the elastix output so that it's not output on the screen
    opts.verbose = 0;
end
if (~isfield(opts, 'outfile'))
    opts.outfile = '';
end
if (~isfield(opts, 'AutoDefaultPixelValue'))
    opts.AutoDefaultPixelValue = false;
end

% preprocess transform
if (isempty(t))
    
    % if the transform is empty, we return the input image
    sciout = scimat;
    return
    
elseif (ischar(t))
    
    % if the transform is provided as a file, read it into a struct so that
    % we can access its fields, and possibly modify them
    t = elastix_read_file2param(t);

end

% override t.DefaultPixelValue?
if (opts.AutoDefaultPixelValue)
    t.DefaultPixelValue = 0;
end

% extension of output file
if (isfield(t, 'ResultImageFormat'))

    % if user has provided an explicit extension for the output file,
    % that's what elastix is going to produce for the output
    ext = ['.' t.ResultImageFormat];
    
else % output format has to be deduced
    
    if (ischar(scimat)) % input image given as path and filename
    
        % if the user has not provided an extension for the output file, it
        % will have the same as the input
        [~, ~, ext] = fileparts(scimat);
        
    else % input image given as an array
        
        % opts.outfile is ignored
        % default output file format
        ext = '.mha';
        
    end
    
end

% scimat_save writes MetaImage files only as .mha. The default output file
% is .mha where t.ResultImageFormat is "mhd", as in transform structs that
% elastix returns for parameter files asking for "mhd"; transformix still
% writes its result in the format t asks for
saveext = ext;
if (strcmpi(saveext, '.mhd'))
    saveext = '.mha';
end

% input image format
if (ischar(scimat))
    imType = 'char';
elseif (isstruct(scimat))
    imType = 'scimat';
else
    imType = 'array';
end

% input image preprocessing depending on its type
switch (imType) 
    
    case 'char' % if image is provided as a path and filename

        % if user has not provided an output filename, we generate a random
        % one. If he has provided one, we use it
        if (isempty(opts.outfile))
            
            opts.outfile = [tempname saveext];
            
        end
        
        % read image
        scimat = scimat_load(scimat);
    
    case 'array' % if image is provided as plain array, without metadata
    
        % convert to scimat format
        scimat = scimat_im2scimat(scimat);
    
end

% number of channels
nchannel = size(scimat.data, 5);

% name for a temp filename to save and transform each channel. It is
% deleted when this function returns, also when it stops with an error.
% It is always a MetaImage (.mha) file, whatever the output format:
% scimat_save cannot write every format that transformix can produce, and
% MetaImage keeps the spacing and offset of the image
tmpfilename = [tempname '.mha'];
cleanTmp = onCleanup(@() delete_temp_file(tmpfilename)); %#ok<NASGU>

% auxiliary variable to keep one channel at a time
scich = scimat;
% keep only the spatial axes, as elastix() does for its temp files: a
% scimat made from an X-Y-Z-T-C array has a 4th (time) axis, and
% scimat_save cannot write a channel with that axis to a MetaImage file
if size(scich.data, 3) == 1
    scich.axis = scich.axis(1:min(2, numel(scich.axis)));
else
    scich.axis = scich.axis(1:min(3, numel(scich.axis)));
end

% loop channels
for I = 1:nchannel
    
    % extract channel from full image
    scich.data = scimat.data(:, :, :, :, I);
    
    % smart estimation of background colour for newly added pixels
    if (opts.AutoDefaultPixelValue)
        
        % we assume as background the typical intensity voxel for this
        % channel
        t.DefaultPixelValue = median(scich.data(:));
        
    end
    
    % save channel to temp file
    scimat_save(tmpfilename, scich);
    
    % apply transform to channel
    sciaux = warp_image(t, tmpfilename, ext, opts);
    
    % aggregate channel
    if (I == 1)
        sciout = sciaux;
    else
        sciout.data(:, :, :, :, I) = sciaux.data;
    end
end

% format output
switch (imType) 
    
    case 'char' % input image given as path and filename
        
        % write image to output file
        scimat_save(opts.outfile, sciout);
        
        % return to user the path and name of result file
        sciout = opts.outfile;
        
    case 'array' % input image given as plain array
        
        sciout = sciout.data;
end

% the temp file is deleted by the onCleanup object when the function returns

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% nested functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% warp_image: auxiliary function to warp one channel of the image
function sciout = warp_image(t, imfile, ext, opts)

% create temp directory for the output. It is deleted when this function
% returns, also when it stops with an error, as is the temporary parameter
% file below
outdir = tempname;
mkdir(outdir)
cleanOutdir = onCleanup(@() delete_temp_dir(outdir)); %#ok<NASGU>

% process the transform parameters
if (isstruct(t))
    
    % if the transformation parameters are provided as a struct, create a
    % temporary text file with them, so that we can pass it to transformix
    tfile = elastix_write_param2file([], t);
    delete_tfile = true;
    
elseif (ischar(t))
    
    % if the transform is provided as a file, we will pass it to
    % transformix, so we don't need to do anything else here
    tfile = t;
    delete_tfile = false;
    
else
    
    error('T must be a struct, or a path and filename')
    
end
cleanTfile = onCleanup(@() delete_param_file(tfile, delete_tfile)); %#ok<NASGU>

% apply transformation to image. All paths are quoted, as they can contain
% spaces (e.g. a temp folder under a Windows user name with a space)
[status, cmdout] = run_command(['transformix'...
    ' -tp ' shell_quote(tfile) ...
    ' -in ' shell_quote(imfile) ...
    ' -out ' shell_quote(outdir) ...
    ], opts.verbose);
if (status ~= 0)
    error_command_failed('transformix', 'Transformation failed', status, ...
        cmdout, [outdir filesep 'transformix.log'])
end

% read output image
sciout = scimat_load([outdir filesep 'result' ext]);

end

%% delete_temp_file(), delete_param_file(), delete_temp_dir()
%
% called by the onCleanup objects. They delete a temporary image file, a
% temporary parameter file (and the nested initial transform files written
% with it, if this function created it), or a temporary output directory,
% if they exist
function delete_temp_file(filename)

if (exist(filename, 'file') == 2)
    delete(filename)
end

end

function delete_param_file(filename, delete_tempfile)

if (delete_tempfile && exist(filename, 'file') == 2)
    elastix_delete_param_file(filename)
end

end

function delete_temp_dir(dirname)

if (exist(dirname, 'dir') == 7)
    [success, msg] = rmdir(dirname, 's');
    if (~success)
        warning('transformix:cleanup', 'Cannot delete temp directory %s: %s', ...
            dirname, msg)
    end
end

end

%% shell_quote()
%
% quote a path for the shell that system() runs the command in: cmd.exe on
% Windows (double quotes; a Windows path cannot contain "), a POSIX shell
% elsewhere (single quotes, so that $, ` and \ in a path are taken
% literally; a ' in the path is written as '\'')
function q = shell_quote(p)

if (ispc)
    q = ['"' p '"'];
else
    q = ['''' strrep(p, '''', '''\''''') ''''];
end

end

%% run_command()
%
% run transformix and return its exit status and, unless VERBOSE, its
% output. Octave's system() returns only the standard output, so there the
% standard error is redirected to it, to be able to report the messages of
% the shell and of the program
function [status, cmdout] = run_command(comm, verbose)

if (exist('OCTAVE_VERSION', 'builtin'))
    comm = [comm ' 2>&1'];
end
if (verbose)
    status = system(comm);
    cmdout = '';
else
    % hide command output
    [status, cmdout] = system(comm);
end

end

%% error_command_failed()
%
% raise an error after transformix (PROG) returned a non-zero exit STATUS.
% PREFIX is the start of the message ('Transformation failed'), CMDOUT the
% command output ('' in verbose mode) and LOGFILE the log file that the
% program writes into its output directory. (The same function is in
% elastix.m.)
function error_command_failed(prog, prefix, status, cmdout, logfile)

haslog = (exist(logfile, 'file') == 2);

% the program did not start. On Windows the shell then exits with status 1,
% like a failed transformation, and its message depends on the language of
% the system, so we also look for the program in the PATH ourselves
if (~haslog && (~program_on_path(prog) || ...
        ~isempty(strfind(cmdout, 'is not recognized as an internal or external command'))))
    if (ispc)
        example = 'C:\path\to\elastix';
    else
        example = '/path/to/elastix/bin';
    end
    error([prog ':notFound'], '%s', [prefix ': ' prog ' was not found on ' ...
        'the system PATH. Add the folder that contains elastix and ' ...
        'transformix to the PATH, e.g. with setenv(''PATH'', [''' example ...
        ''' pathsep getenv(''PATH'')]), and check that system(''' prog ...
        ' --version'') works.'])
end

% otherwise, quote what the program wrote about the problem, preferably
% from its log file, which is complete
msg = [prefix ': ' prog ' exited with status ' num2str(status) '.'];
msglines = {};
if (haslog)
    msglines = error_lines(fileread(logfile));
    [~, name, ext] = fileparts(logfile);
    origin = [name ext];
end
if (isempty(msglines) && ~isempty(strtrim(cmdout)))
    msglines = error_lines(cmdout);
    origin = 'its output';
end
if (isempty(msglines))
    msg = [msg ' Its output is printed above if opts.verbose = 1; otherwise run with opts.verbose = 1 to see it.'];
else
    msg = [msg ' From ' origin ':' sprintf('\n  %s', msglines{:})];
end
error([prog ':failed'], '%s', msg)

end

%% program_on_path()
%
% whether program PROG is in one of the folders of the system PATH (or, on
% Windows, in the current folder, which the Windows shell searches first)
function found = program_on_path(prog)

folders = regexp(getenv('PATH'), pathsep, 'split');
if (ispc)
    % cmd.exe searches the current folder first, unless the environment
    % variable NoDefaultCurrentDirectoryInExePath is set
    if (isempty(getenv('NoDefaultCurrentDirectoryInExePath')))
        folders = [{pwd} folders];
    end
    exts = regexp(getenv('PATHEXT'), ';', 'split');
    if (isempty(getenv('PATHEXT')))
        exts = {'.com', '.exe', '.bat', '.cmd'};
    end
else
    exts = {''};
end
found = false;
for I = 1:length(folders)
    folder = strrep(folders{I}, '"', '');
    for J = 1:length(exts)
        if (~isempty(folder) && exist(fullfile(folder, [prog exts{J}]), 'file') == 2)
            found = true;
            return
        end
    end
end

end

%% error_lines()
%
% lines of a transformix log (or command output) that describe an error:
% the lines that contain "error" (in any case), the last "Stopping
% condition", and each exception "Description:" with the lines that follow
% it up to the next empty line. The copy of the parameter file in the log
% is skipped. If there are no such lines, the last 5 lines. At most the
% last 20 of them are returned
function txtlines = error_lines(txt)

txtlines = regexprep(regexp(txt, '\n', 'split'), '\s+$', '');
inparam = cumsum(~cellfun(@isempty, strfind(txtlines, 'start of ParameterFile'))) ...
    - cumsum(~cellfun(@isempty, strfind(txtlines, 'end of ParameterFile')));
keep = ~cellfun(@isempty, regexpi(txtlines, 'error', 'once')) & (inparam == 0);
keep(find(~cellfun(@isempty, strfind(txtlines, 'Stopping condition')), 1, 'last')) = true;
for I = find(~cellfun(@isempty, regexp(txtlines, '^\s*Description:', 'once')))
    J = I;
    while (J <= length(txtlines) && J < I + 12 && ~isempty(txtlines{J}))
        keep(J) = true;
        J = J + 1;
    end
end
if (~any(keep))
    nonempty = find(~cellfun(@isempty, txtlines));
    keep(nonempty(max(1, end - 4):end)) = true;
end
txtlines = txtlines(keep);
txtlines = txtlines(max(1, end - 19):end);

end
