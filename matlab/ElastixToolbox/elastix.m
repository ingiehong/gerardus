function [t, movingReg, iterInfo] = elastix(regParam, fixed, moving, opts)
% ELASTIX  Matlab interface to the image registration program "elastix".
%
% ELASTIX is a simple interface to the command line program "elastix"
%
%   http://elastix.isi.uu.nl/
%
% Command-line "elastix" is a powerful image registration program, but it
% requires that input images are provided as files, and returns the results
% (transform parameters, registered image, etc) as files in a directory.
% This is not so convenient when using Matlab, so this interface function
% allows to pass images either as filenames or as image arrays, and
% transparently takes care of creating temporary files and directories,
% reading the result to Matlab variables, and cleaning up afterwards.
%
% [T, MOVINGREG, ITERINFO] = ELASTIX(REGPARAM, FIXED, MOVING, OPTS)
%
%   REGPARARM are the registration parameters for elastix, given either as
%   a struct or a string with the path and name of a text file, e.g.
%   '/path/to/ParametersTranslation2D.txt'.
%
%   FIXED, MOVING are the images to register. They can be given as:
%
%     * file names (e.g. 'im1.mha', 'im2.tif')
%     * scimat structs (see "help scimat" for details)
%     * image arrays (e.g. im = checkerboard(10))
%
%   Images can have one channel (grayscale) or more (e.g. RGB colour
%   images). In the case of multi-channel images, we use the "multi-image"
%   feature in elastix (see section 6.1.1 "Image registration with multiple
%   metrics and/or images" in the elastix manual), with all channels
%   contributing equally to the combined cost function. FIXED and MOVING
%   must have the same number of channels.
%
%   OPTS is a struct where the fields contain options for the algorithm:
%
%     verbose: (def 0) If 0, it hides all the elastix command output to the
%              screen.
%
%     outfile: (def '') Path and name of output image file to save
%              registered image to. This option is ignored when MOVING is
%              an image array.
%
%     t0:      (def '') Struct or filename with an initial transform (see T
%              below for format). t0 is applied to the image before the
%              registration is run. Field
%              t0.InitialTransformParametersFileName allows to provide
%              another transform that will be applied before t0, and so on
%              iteratively. Note: It seems that t0 does not work well in
%              conjuction with masks, and it causes "Too many samples map
%              outside moving image buffer".
%
%     fMask:   (def '') Mask for the fixed image. Only voxels == 1 are
%              considered for the registration.
%
%     mMask:   (def '') Mask for the moving image. Only voxels == 1 are
%              considered for the registration.
%
%   T is a struct with the contents of the parameter transform file
%   (OUTDIR/TransformParameters.0.txt), e.g.
%
%                             Transform: 'TranslationTransform'
%                    NumberOfParameters: 2
%                   TransformParameters: [-2.4571 0.3162]
%    InitialTransformParametersFileName: 'NoInitialTransform'
%                HowToCombineTransforms: 'Compose'
%                   FixedImageDimension: 2
%                  MovingImageDimension: 2
%           FixedInternalImagePixelType: 'float'
%          MovingInternalImagePixelType: 'float'
%                                  Size: [2592 1944]
%                                 Index: [0 0]
%                               Spacing: [1 1]
%                                Origin: [0 0]
%                             Direction: [1 0 0 1]
%                   UseDirectionCosines: 'true'
%                  ResampleInterpolator: 'FinalBSplineInterpolator'
%        FinalBSplineInterpolationOrder: 3
%                             Resampler: 'DefaultResampler'
%                     DefaultPixelValue: 0
%                     ResultImageFormat: 'png'
%                  ResultImagePixelType: 'unsigned char'
%                   CompressResultImage: 'false'
%
%   The format of the transforms is:
%
%     'TranslationTransform': [tx ty].
%     'EulerTransform':       [rotation(rad) tx ty].
%     'BSplineTransform':     [dx1 dx2 ... dxN dy1 dy2 ... dyN]. These
%                             values represent the displacement of the
%                             control grid points, not their coordinates.
%
%   Note: In Elastix x -> rows, y -> columns, the opposite of Matlab's
%   convention. If you use elastix_bspline_grid or
%   elastix_bspline_grid2param, though, B-spline parameters are transposed
%   to follow Matlab's convention.
%
%   If T is a sequence of transforms, e.g.
%
%     tb.Transform = 'BSplineTransform';
%     tb.InitialTransformParametersFileName = ta;
%
%     ta.Transform = 'EulerTransform';
%     ta.InitialTransformParametersFileName = 'NoInitialTransform';
%
%   The EulerTransform (ta) is applied first to the image, followed by the
%   BSplineTransform (tb).
%
%   MOVINGREG is the result of registering MOVING onto FIXED. MOVINGREG is
%   the same type as MOVING (i.e. image array, scimat struct or path and
%   filename). In the path and filename case, an image file will we created
%   with path and name MOVINGREG=PARAM.outfile. If PARAM.outfile is not
%   provided or empty, then the registered image is deleted and
%   MOVINGREG=''. For multi-channel images (e.g. RGB colour images),
%   MOVINGREG will correspond to the first channel only, as this is the
%   output provided by elastix. When MOVING is an image array or a scimat
%   struct, the other channels are transformed with transformix and
%   concatenated along the 5th dimension of MOVINGREG. When MOVING is a
%   file name, apply the transform to MOVING with transformix() to obtain
%   the multi-channel result.
%
%   ITERINFO is a struct with the details of the elastix optimization
%   (OUTDIR/IterationInfo.0.R<level>.txt), e.g.
%
%        ItNr: [10x1 double]
%      Metric: [10x1 double]
%    StepSize: [10x1 double]
%    Gradient: [10x1 double]
%        Time: [10x1 double]
%       Level: {1x4 cell}
%  LevelIndex: [0 1 2 3]
%
%   The top fields describe the first (coarsest) resolution level, R0,
%   as in earlier versions; ITERINFO.Level{L} has the same fields for
%   each level, so the final metric value, that of the finest level, is
%   ITERINFO.Level{end}.Metric(end). See elastix_read_reg_output.
%
%   Errors: if the elastix program is not found on the system PATH, the
%   error identifier is 'elastix:notFound'. If elastix fails, it is
%   'elastix:failed', and the message ('Registration failed: ...') quotes
%   the lines of elastix.log that describe the problem. The temporary files
%   and folders created by this function are deleted in both cases; files
%   provided by the user are never deleted.
%
% See also: transformix, elastix_read_file2param, elastix_write_param2file,
% elastix_read_reg_output.

% Author: Ramon Casero <rcasero@gmail.com>
% Copyright © 2014-2015 University of Oxford
% Version: 0.5.4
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
narginchk(3, 4);
nargoutchk(0, 3);

if (isempty(regParam))
    error('REGPARAM must be a .txt file or a struct with the registration parameters for elastix')
end

% defaults
if (nargin < 4 || isempty(opts) || ~isfield(opts, 'verbose'))
    % capture the elastix output so that it's not output on the screen
    opts.verbose = 0;
end
if (nargin < 4 || isempty(opts) || ~isfield(opts, 'outfile'))
    % no name provided for the output file
    opts.outfile = '';
end
if (nargin < 4 || isempty(opts) || ~isfield(opts, 't0'))
    % no initial transform provided
    opts.t0 = '';
end
if (nargin < 4 || isempty(opts) || ~isfield(opts, 'fMask'))
    % no fixed image mask provided
    opts.fMask = '';
end
if (nargin < 4 || isempty(opts) || ~isfield(opts, 'mMask'))
    % no moving image mask provided
    opts.mMask = '';
end

% Each temporary file or folder created below gets an onCleanup object, so
% that it is deleted when this function returns, also when it stops with
% an error. Files provided by the user are never deleted

% input parameters and initial transform can be either filename or struct.
% We want to have both, as we need the file for elastix, and the struct for
% some checks in this function
[regParam, paramfile, delete_paramfile] = filename_struct_param(regParam);
cleanParam = onCleanup(@() delete_param_file(paramfile, delete_paramfile)); %#ok<NASGU>
[opts.t0, t0file, delete_t0file] = filename_struct_param(opts.t0);
cleanT0 = onCleanup(@() delete_param_file(t0file, delete_t0file)); %#ok<NASGU>

% if images are given as arrays instead of filenames, we need to create 
% temporary files with the images so that elastix can work with them
[fixedfile, delete_fixedfile] = create_temp_file_if_array_image(fixed, '.mha');
cleanFixed = onCleanup(@() delete_temp_image(fixedfile, delete_fixedfile)); %#ok<NASGU>
[movingfile, delete_movingfile] = create_temp_file_if_array_image(moving, '.mha');
cleanMoving = onCleanup(@() delete_temp_image(movingfile, delete_movingfile)); %#ok<NASGU>

% check that fixed and moving images have the same number of channels
if (size(fixedfile, 1) ~= size(movingfile, 1))
    error('Fixed and moving image must have the same number of channels')
end

% check that registration parameters are correct for multichannel images
if (size(fixedfile, 1) > 1)
    if (~strcmp(regParam.Registration, 'MultiMetricMultiResolutionRegistration'))
        error('Multi-channel image registration requires regParam.Registration = ''MultiMetricMultiResolutionRegistration''.')
    end
end

% if masks are given as arrays instead of filenames, we need to create 
% temporary files with the images so that elastix can work with them
[fMaskfile, delete_fMaskfile] = create_temp_file_if_array_image(opts.fMask, '.mha');
cleanFMask = onCleanup(@() delete_temp_image(fMaskfile, delete_fMaskfile)); %#ok<NASGU>
[mMaskfile, delete_mMaskfile] = create_temp_file_if_array_image(opts.mMask, '.mha');
cleanMMask = onCleanup(@() delete_temp_image(mMaskfile, delete_mMaskfile)); %#ok<NASGU>

if (ischar(moving))
    
    % if moving image is given as a filename, then we'll save the
    % registered image to the path provided by the user. If the user has
    % not provided an output name, then the result image will not be
    % returned. This is useful when we only need the transformation
    if (~isfield(opts, 'outfile'))
        opts.outfile = '';
    end
    
else
    
    % if moving image was provided as an image, the output will be an
    % image array in memory, and we can ignore the output directory, as it
    % will not be saved to a file
    opts.outfile = '';
    
end

% create temp directory for output
tempoutdir = tempname;
success = mkdir(tempoutdir);
if (~success)
    error(['Cannot create temp directory for registration output: ' tempoutdir])
end
cleanOutdir = onCleanup(@() delete_temp_dir(tempoutdir)); %#ok<NASGU>

% create text string with the command to run elastix. All paths are
% quoted, as they can contain spaces (e.g. a temp folder under a Windows
% user name with a space)
comm = 'elastix ';
for I = 1:size(fixedfile, 1)
    comm = [...
        comm ...
        ' -f' num2str(I-1) ' ' shell_quote(fixedfile(I, :)) ...
        ' -m' num2str(I-1) ' ' shell_quote(movingfile(I, :)) ...
        ];
end
comm = [...
    comm ...
    ' -out ' shell_quote(tempoutdir) ...
    ' -p ' shell_quote(paramfile)
    ];
if (~isempty(opts.t0))
    comm = [...
        comm ...
        ' -t0 ' shell_quote(t0file) ...
        ];
end
if (~isempty(opts.fMask))
    comm = [...
        comm ...
        ' -fMask ' shell_quote(fMaskfile) ...
        ];
end
if (~isempty(opts.mMask))
    comm = [...
        comm ...
        ' -mMask ' shell_quote(mMaskfile) ...
        ];
end

% run elastix
[status, cmdout] = run_command(comm, opts.verbose);
if (status ~= 0)
    error_command_failed('elastix', 'Registration failed', status, cmdout, ...
        [tempoutdir filesep 'elastix.log'])
end

if (ischar(moving))
    
    % check that the registration produced the expected output image
    regfile = dir([tempoutdir filesep 'result.0.' regParam.ResultImageFormat]);
    if (isempty(regfile))
        error('elastix:noOutput', '%s', ['Elastix did not produce an output ' ...
            'registration (no result.0.' regParam.ResultImageFormat '; check ' ...
            'ResultImageFormat and WriteResultImage in the parameter file)'])
    end
    
    % read elastix result
    [t, ~, iterInfo] = elastix_read_reg_output(tempoutdir);
    
    % check that the output file extension matches the extension of the
    % output filename, and give a warning if they don't match
    if (~isempty(opts.outfile))
        
        [~, ~, regfile_ext] = fileparts(regfile.name);
        [~, ~, outfile_ext] = fileparts(opts.outfile);
        if (~strcmpi(regfile_ext, outfile_ext))
            warning('Gerardus:BadFileExtension', ...
                [ 'Elastix produced a ' regfile_ext ...
                ' image, but user asked to save to format ' outfile_ext])
        end
        
        % the first output argument will be the path to the output file,
        % rather than the image itself
        movingReg = opts.outfile;
        
        % move the result image to the directory requested by the user (a
        % .mhd header with its data file, see move_result_image)
        move_result_image([tempoutdir filesep regfile.name], movingReg);
        
    else
        
        % the first output argument will be the path to the output file, rather
        % than the image itself
        movingReg = '';
        
    end
    
    
else
    
    % read elastix result
    [t, movingReg, iterInfo] = elastix_read_reg_output(tempoutdir);
    
end

% If multi-channel registration, use transformix to get other channel
% images (elastix only returns a single channel image after multi-channel registration)
% For now, only when elastix is given a structure.
if ndims(movingfile)>1 && (~ischar(moving))
    for i=2:size(movingfile,1)
        % Use tranformix to register other channel
        [status, cmdout] = run_command(['transformix' ...
            ' -in ' shell_quote(movingfile(i,:)) ...
            ' -out ' shell_quote(tempoutdir) ...
            ' -tp ' shell_quote([tempoutdir filesep 'TransformParameters.0.txt'])], false);
        if (status ~= 0)
            error_command_failed('transformix', ...
                ['Transformation failed (channel ' num2str(i) ' of the multi-channel registration)'], ...
                status, cmdout, [tempoutdir filesep 'transformix.log'])
        end

        % the result file can be in many different formats
        resultfile = dir([tempoutdir filesep 'result.' t.ResultImageFormat]);
        if (isempty(resultfile))
            error('elastix:noOutput', '%s', ['No image result file for additional channels: ' ...
                tempoutdir filesep 'result.' t.ResultImageFormat])
        end
        % read the image
        movingRegTemp = scimat_load([tempoutdir filesep resultfile.name]);
        movingReg.data= cat(5, movingReg.data, movingRegTemp.data);
        delete_image([tempoutdir filesep resultfile.name]);
    end
end
    
% the temp files and directories are deleted by the onCleanup objects when
% the function returns
if (delete_t0file)
    % elastix 5 writes the initial transform as
    % InitialTransformParameterFileName, which elastix_read_file2param does
    % not follow: t would point to the temporary t0 file, deleted when this
    % function returns. Return the initial transform as the struct it was
    % given as, under the elastix 4 name, which elastix_write_param2file
    % and elastix_delete_param_file follow and elastix 5 still reads
    if (isfield(t, 'InitialTransformParameterFileName'))
        t = rmfield(t, 'InitialTransformParameterFileName');
        t.InitialTransformParametersFileName = opts.t0;
    end
    if (isfield(t, 'InitialTransformParametersFileName') ...
            && ischar(t.InitialTransformParametersFileName))
        % if the transform is returned as a filename, the only one that is
        % going to be preserved is the top transform. The nested ones will
        % be deleted, so we cannot return filenames for them
        t.InitialTransformParametersFileName = 'NoInitialTransform';
    end
end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% nested functions

%% create_temp_file_if_array_image()
%
% check whether an input image is provided as an array or as a path to a
% file. If the former, then save the image to a temp file so that it can be
% processed by elastix
%
% file: filename or array with the input image
% extOut: extension of the temp files we use internally
function [filename, delete_tempfile] = create_temp_file_if_array_image(file, extTemp)

if (isempty(file)) % no filename or array provided by the user
    
    % this option is useful for the fixed and moving masks, when they are
    % not provided by the user, and thus file==''
    filename = '';
    delete_tempfile = false;
    
    return
    
end

% find number of channels
if (ischar(file)) % user has provided a filename

    [~, ~, extIn] = fileparts(file);
    
    % read file metadata block (we need to know whether the image is
    % grayscale or colour    
    switch (extIn) % type of input file
        
        case {'.mha', '.mhd'} % MetaImage format from ITK
            
            % open file to read
            fid = fopen(file, 'r');
            if (fid <= 0)
                error(['Cannot open file: ' file])
            end
            
            % initialize variable to save number of channels
            nchannel = [];
            
            % process text header, and stop if we get to the raw data
            while (true)
                
                % read text header line
                tline = fgetl(fid);
                
                % if end of text header stop reading
                % Warning: this only works if the first voxel=0. Otherwise, we
                % would read some voxels as part of a header line. To avoid it,
                % we now break after finding ElementDataFile
                if (tline(1) == 0), break, end
                
                % find location of "=" sign
                idx = strfind(tline, '=');
                if isempty(idx), break, end
                
                switch getlabel(tline, idx)
                    case 'ElementNumberOfChannels'
                        nchannel = getnumval(tline, idx);
                        break
                end
                
            end
            
            % close file
            fclose(fid);
            
        otherwise % '.png', '.tif'
    
            % read image header
            info = imfinfo(file);
            
            % number of image channels
            if (isfield(info, 'SamplesPerPixel'))
                nchannel = info.SamplesPerPixel;
            elseif (isfield(info, 'BitDepth'))
                nchannel = info.BitDepth / 8;
            else
                warning('File does not provide information about number of channels. Assuming 1 channel')
                nchannel = 1;
            end
            
    end
    
elseif (isstruct(file)) % image is a scimat struct
    
        nchannel = size(file.data, 5);
        
else % image is an array
    
        nchannel = size(file, 3);
    
end % find number of channels

% deal with every type of input image (array, filename, 1 or more
% channels...). If it's a grayscale file, then we don't need to do
% anything, because we can just use that file. Otherwise, we read a file
% into a scimat struct, so that we can later write the channels to
% separate files
if (nchannel == 1 && ischar(file)) % grayscale image provided in a file
    
    % input is a filename already, and image is grayscale. Thus we don't
    % need to create a temp file
    delete_tempfile = false;
    filename = file;
    
    return

elseif (ischar(file)) % filename, more than one channel
    
    % load image
    file = scimat_load(file);
    
elseif (~isstruct(file)) % array, but no metainformation (no scimat)
    
    % convert the array to a scimat struct
    file = scimat_im2scimat(reshape(file, ...
        size(file, 1), size(file, 2), 1, 1, nchannel));
    
end

% if we reach this point, the image is in a scimat struct. We are going to
% save each channel into a separate file (whether its 1 channel or more)
    
% create temp files to save the channels of the image
delete_tempfile = true;
filename = char(zeros(nchannel, length(tempname) + length(extTemp), 'uint8'));
scichan = file;
if size(scichan.data,3)==1  % Truncate time dimension but avoid discarding z-axis if present 
    scichan.axis = scichan.axis(1:2);
else
    scichan.axis = scichan.axis(1:3);
end
for I = 1:nchannel
    
    % create a temp filename for the image
    [pathstr, name] = fileparts(tempname);
    filename(I, :) = [pathstr filesep name extTemp];
    
    % extract one channel
    scichan.data = file.data(:, :, :, :, I);
    
    % write the channel to temp file
    scimat_save(filename(I, :), scichan);
    
end

end % function ... = create_temp_file_if_array_image(...)

%% filename_struct_param()
%
% parameters can be provided as a struct or filename. This function deals
% with both cases. If it's a struct, it writes it to a temp file. If it's a
% filename, it loads the file as a struct.
%
% Input:
%
%   param: filename or scimat struct
%
% Output:
%
%   param: always a scimat struct
%
%   filename: always a filename
%
%   delete_tempfile: whether the param file has to be deleted when we are
%          done with it. That's the case when we had to create a temp file.
function [param, filename, delete_tempfile] = filename_struct_param(param)

if (isempty(param))

    % nothing provided. This is useful for T0, as the user will not always
    % provide an initial transform
    filename = '';
    delete_tempfile = false;
    
elseif (isstruct(param))

    % create a temp file for the parameter file
    filename = elastix_write_param2file('', param);
    delete_tempfile = true;
    
elseif (ischar(param))
    
    % we are going to use the file provided by the user, and will not
    % delete it afterwards (the path is quoted on the elastix command line)
    filename = param;
    delete_tempfile = false;

    % we read the file
    param = elastix_read_file2param(param);
    
else
    
    error('REGPARAM must be a struct or file name')
    
end

end

%% move_result_image()
%
% move the result image SRC that elastix wrote into its temp output folder
% to DST. A MetaImage header (.mhd) keeps the voxel data in the separate
% file that its ElementDataFile line names (e.g. result.0.raw), which would
% otherwise be deleted with the temp folder: that file is moved next to DST,
% named after it (e.g. registered.mhd -> registered.raw), and the header
% saved as DST names the new data file
function move_result_image(src, dst)

[~, ~, ext] = fileparts(src);
if (~strcmpi(ext, '.mhd'))
    movefile(src, dst);
    return
end
hdr = fileread(src);
[tok, i0, i1] = regexp(hdr, '^ElementDataFile[ \t]*=[ \t]*([^\r\n]*[^\r\n \t])', ...
    'tokens', 'start', 'end', 'once', 'lineanchors');
if (isempty(tok) || strcmpi(tok{1}, 'LOCAL'))
    movefile(src, dst);
    return
end
srcdir = fileparts(src);
[dstdir, dstname] = fileparts(dst);
[~, ~, dataext] = fileparts(tok{1});
datafile = [dstname dataext];
movefile(fullfile(srcdir, tok{1}), fullfile(dstdir, datafile));
fid = fopen(dst, 'w');
if (fid < 0)
    error('elastix:outfile', 'Cannot write the output file %s', dst)
end
fprintf(fid, '%s', [hdr(1:i0-1) 'ElementDataFile = ' datafile hdr(i1+1:end)]);
fclose(fid);

end

%% delete_image()
%
% delete one or more files containing the channels of an image
function delete_image(filename)

for I = 1:size(filename, 1)
    delete(filename(I, :))
end

end

%% delete_temp_image(), delete_param_file(), delete_temp_dir()
%
% called by the onCleanup objects. They delete a temporary image (one file
% per channel, one per row of FILENAME), a temporary parameter file (and
% the nested initial transform files written with it), or the temporary
% output directory, if this function created them and they still exist
function delete_temp_image(filename, delete_tempfile)

if (~delete_tempfile)
    return
end
for I = 1:size(filename, 1)
    if (exist(filename(I, :), 'file') == 2)
        delete(filename(I, :))
    end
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
        warning('elastix:cleanup', 'Cannot delete temp directory %s: %s', ...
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
% run a command (elastix or transformix) and return its exit status and,
% unless VERBOSE, its output. Octave's system() returns only the standard
% output, so there the standard error is redirected to it, to be able to
% report the messages of the shell and of the program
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
% raise an error after elastix or transformix (PROG) returned a non-zero
% exit STATUS. PREFIX is the start of the message (e.g. 'Registration
% failed'), CMDOUT the command output ('' in verbose mode) and LOGFILE the
% log file that the program writes into its output directory
function error_command_failed(prog, prefix, status, cmdout, logfile)

haslog = (exist(logfile, 'file') == 2);

% the program did not start. On Windows the shell then exits with status 1,
% like a failed registration, and its message depends on the language of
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
% lines of an elastix or transformix log (or command output) that describe
% an error: the lines that contain "error" (in any case), the last
% "Stopping condition", and each exception "Description:" with the lines
% that follow it up to the next empty line. The copy of the parameter file
% in the log is skipped. If there are no such lines, the last 5 lines. At
% most the last 20 of them are returned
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

% helper function to parse lines of .mha header
function s = getlabel(s, idx)
s = strtrim(s(1:idx-1));
end
function n = getnumval(s, idx)
n = str2num(s(idx+1:end));
end
