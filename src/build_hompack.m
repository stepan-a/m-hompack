function build_hompack(target)
%BUILD_HOMPACK  Compile HOMPACK90 MEX files.
%
%   build_hompack          — build all MEX files
%   build_hompack('clean') — remove compiled files
%   build_hompack('fixpnf')— build only fixpnf_mex

if nargin < 1, target = 'all'; end

src_dir = fileparts(mfilename('fullpath'));
prj_dir = fileparts(src_dir);  % project root
f90_dir = fullfile(prj_dir, 'f90', 'src');
out_dir = fullfile(prj_dir, 'matlab', 'private');

% Ensure output directory exists
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

% --- clean ---
if strcmp(target, 'clean')
    delete(fullfile(out_dir, '*.mex*'));
    delete(fullfile(src_dir, '*.o'));
    delete(fullfile(src_dir, '*.mod'));
    fprintf('Clean done.\n');
    return
end

% Compiler flags
% -std=legacy : HOMPACK90.f uses legacy fixed-form constructs
% -fPIC       : required for shared libraries (MEX)
% -I<src_dir> : find .mod files produced by earlier compilations
fflags = sprintf('FFLAGS="$FFLAGS -std=legacy -fPIC -I%s"', src_dir);

% ================================================================
% Step 1 : compile HOMPACK90.f  →  HOMPACK90.o + .mod files
% ================================================================
obj_hompack = fullfile(src_dir, 'HOMPACK90.o');
if needs_rebuild(obj_hompack, fullfile(f90_dir, 'HOMPACK90.f'))
    fprintf('Compiling HOMPACK90.f ...\n');
    mex('-c', '-v', fflags, ...
        fullfile(f90_dir, 'HOMPACK90.f'), ...
        '-outdir', src_dir);
end

% ================================================================
% Step 2 : compile LAPACK.f  →  LAPACK.o
% ================================================================
obj_lapack = fullfile(src_dir, 'LAPACK.o');
if needs_rebuild(obj_lapack, fullfile(f90_dir, 'LAPACK.f'))
    fprintf('Compiling LAPACK.f ...\n');
    mex('-c', '-v', fflags, ...
        fullfile(f90_dir, 'LAPACK.f'), ...
        '-outdir', src_dir);
end

% ================================================================
% Step 3 : compile callback_module.F90  →  callback_module.o
% ================================================================
obj_cbmod = fullfile(src_dir, 'callback_module.o');
if needs_rebuild(obj_cbmod, fullfile(src_dir, 'callback_module.F90'))
    fprintf('Compiling callback_module.F90 ...\n');
    mex('-c', '-v', fflags, ...
        fullfile(src_dir, 'callback_module.F90'), ...
        '-outdir', src_dir);
end

% ================================================================
% Step 4 : compile callbacks_dense.F90  →  callbacks_dense.o
% ================================================================
obj_cbdense = fullfile(src_dir, 'callbacks_dense.o');
if needs_rebuild(obj_cbdense, fullfile(src_dir, 'callbacks_dense.F90'))
    fprintf('Compiling callbacks_dense.F90 ...\n');
    mex('-c', '-v', fflags, ...
        fullfile(src_dir, 'callbacks_dense.F90'), ...
        '-outdir', src_dir);
end

% ================================================================
% Step 5 : compile callbacks_sparse.F90  ->  callbacks_sparse.o
% ================================================================
obj_cbsparse = fullfile(src_dir, 'callbacks_sparse.o');
if needs_rebuild(obj_cbsparse, fullfile(src_dir, 'callbacks_sparse.F90'))
    fprintf('Compiling callbacks_sparse.F90 ...\n');
    mex('-c', '-v', fflags, ...
        fullfile(src_dir, 'callbacks_sparse.F90'), ...
        '-outdir', src_dir);
end

% ================================================================
% Step 6 : compile callbacks_polsys.f  ->  callbacks_polsys.o
% ================================================================
obj_cbpolsys = fullfile(src_dir, 'callbacks_polsys.o');
if needs_rebuild(obj_cbpolsys, fullfile(src_dir, 'callbacks_polsys.f'))
    fprintf('Compiling callbacks_polsys.f ...\n');
    mex('-c', '-v', fflags, ...
        fullfile(src_dir, 'callbacks_polsys.f'), ...
        '-outdir', src_dir);
end

% ================================================================
% Step 7 : link dense driver MEX files
% ================================================================
dense_objs = {obj_cbmod, obj_cbdense, obj_hompack, obj_lapack};

if any(strcmp(target, {'all', 'fixpnf'}))
    build_driver('fixpnf', src_dir, out_dir, fflags, dense_objs);
end
if any(strcmp(target, {'all', 'fixpqf'}))
    build_driver('fixpqf', src_dir, out_dir, fflags, dense_objs);
end
if any(strcmp(target, {'all', 'fixpdf'}))
    build_driver('fixpdf', src_dir, out_dir, fflags, dense_objs);
end

% ================================================================
% Step 8 : link POLSYS1H MEX file
% ================================================================
polsys_objs = {obj_cbpolsys, obj_hompack, obj_lapack};

if any(strcmp(target, {'all', 'polsys1h'}))
    build_driver('polsys1h', src_dir, out_dir, fflags, polsys_objs);
end

% ================================================================
% Step 9 : link sparse driver MEX files
% ================================================================
sparse_objs = {obj_cbmod, obj_cbsparse, obj_hompack, obj_lapack};

if any(strcmp(target, {'all', 'fixpns'}))
    build_driver('fixpns', src_dir, out_dir, fflags, sparse_objs);
end
if any(strcmp(target, {'all', 'fixpqs'}))
    build_driver('fixpqs', src_dir, out_dir, fflags, sparse_objs);
end
if any(strcmp(target, {'all', 'fixpds'}))
    build_driver('fixpds', src_dir, out_dir, fflags, sparse_objs);
end

% Clean up .mod files (compiler artifacts, not needed at runtime)
delete(fullfile(src_dir, '*.mod'));
mod_cwd = dir('*.mod');
for i = 1:numel(mod_cwd)
    delete(mod_cwd(i).name);
end

fprintf('Build done.\n');
end

% -----------------------------------------------------------------
function build_driver(name, src_dir, out_dir, fflags, objs)
    gateway = fullfile(src_dir, ['gateway_' name '.F90']);
    if ~exist(gateway, 'file')
        fprintf('  Skipping %s_mex (gateway not yet written)\n', name);
        return
    end
    fprintf('Linking %s_mex ...\n', name);
    args = [{'-v', fflags, gateway}, objs, ...
            {'-output', fullfile(out_dir, [name '_mex'])}];
    mex(args{:});
end

% -----------------------------------------------------------------
function tf = needs_rebuild(obj, src)
%NEEDS_REBUILD  True if obj is missing or older than src.
    if ~exist(obj, 'file')
        tf = true;
    else
        d_obj = dir(obj);
        d_src = dir(src);
        tf = d_src.datenum > d_obj.datenum;
    end
end
