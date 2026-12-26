project('hompack90-matlab', 'fortran',
        version: '1.0',
        meson_version: '>= 0.56.0',
        default_options: ['buildtype=release', 'fortran_std=legacy'])

fc = meson.get_compiler('fortran')

# ==================================================================
# MATLAB configuration
# ==================================================================

matlab_root = get_option('matlab_root')
if matlab_root == ''
  error('matlab_root option must be set. Use -Dmatlab_root=/path/to/MATLAB/R2025b')
endif

# Platform-specific paths and MEX extension
if host_machine.system() == 'linux'
  matlab_arch = 'glnxa64'
  mex_ext = 'mexa64'
elif host_machine.system() == 'darwin'
  matlab_arch = host_machine.cpu_family() == 'aarch64' ? 'maca64' : 'maci64'
  mex_ext = host_machine.cpu_family() == 'aarch64' ? 'mexmaca64' : 'mexmaci64'
elif host_machine.system() == 'windows'
  matlab_arch = 'win64'
  mex_ext = 'mexw64'
else
  error('Unsupported platform: ' + host_machine.system())
endif

matlab_lib_dir = matlab_root / 'bin' / matlab_arch

# ==================================================================
# Compiler flags
# ==================================================================

# -DMATLAB_MEX_FILE selects MATLAB API versioning in matlab_mex.F08
# (uses _800 suffixed C symbols; without it, Octave symbols are used)
add_project_arguments('-DMATLAB_MEX_FILE', language: 'fortran')

# On Windows, the BLAS and LAPACK symbols exported by the MATLAB libraries have
# no trailing underscore
if host_machine.system() == 'windows' and fc.get_id() == 'gcc'
  add_project_arguments('-fno-underscoring', language: 'fortran')
endif

# Legacy Fortran standard is set via default_options in project()
# (handles GCC -std=legacy, Intel -stand none, etc. automatically)

# ==================================================================
# MATLAB libraries
# ==================================================================

libmex     = fc.find_library('mex',      dirs: matlab_lib_dir)
libmx      = fc.find_library('mx',       dirs: matlab_lib_dir)
libmwblas  = fc.find_library('mwblas',   dirs: matlab_lib_dir)
libmwlapack = fc.find_library('mwlapack', dirs: matlab_lib_dir)

# Symbol export: mexFunction (C convention, via bind(c, name='mexFunction'))
if host_machine.system() == 'linux'
  version_map = matlab_root / 'extern' / 'lib' / matlab_arch / 'mexFunction.map'
  mex_link_args = ['-Wl,--version-script,' + version_map]
elif host_machine.system() == 'darwin'
  version_map = matlab_root / 'extern' / 'lib' / matlab_arch / 'mexFunction.map'
  mex_link_args = ['-Wl,-exported_symbols_list,' + version_map]
else
  mex_link_args = [matlab_root / 'extern' / 'lib' / matlab_arch / 'mingw64' / 'mexFunction.def']
endif

# Embed the GCC runtime, so that the MEX files work on machines without gfortran.
# Not done on Linux: libgfortran.a is usually not compiled with -fPIC there, and
# MATLAB ships libgfortran.so.
if get_option('static_runtime')
  if host_machine.system() == 'linux'
    warning('Option static_runtime is ignored on Linux')
  else
    mex_link_args += ['-static-libgfortran', '-static-libquadmath', '-static-libgcc']
  endif
  if host_machine.system() == 'windows'
    mex_link_args += ['-Wl,-Bstatic,--whole-archive', '-lwinpthread',
                      '-Wl,-Bdynamic,--no-whole-archive']
  endif
endif

# ==================================================================
# Upstream HOMPACK90 (compiled once, warnings suppressed)
# ==================================================================

core_lib = static_library('hompack90_core',
  files('f90' / 'src' / 'HOMPACK90.f'),
  fortran_args: ['-w', '-fdefault-integer-8'],
)

# ==================================================================
# Source file groups
# ==================================================================

# MEX API module (Fortran 2008 / ISO_C_BINDING, from Dynare, GPL v3+)
matlab_mex_src = files('src' / 'matlab_mex.F08')

dense_sources = matlab_mex_src + files(
  'src' / 'callback_module.f08',
  'src' / 'callbacks_dense.f08',
)

sparse_sources = matlab_mex_src + files(
  'src' / 'callback_module.f08',
  'src' / 'callbacks_sparse.f08',
)

polsys_sources = files(
  'src' / 'callbacks_polsys.f08',
)

# ==================================================================
# MEX targets
# ==================================================================

mex_kwargs = {
  'dependencies': [libmex, libmx, libmwblas, libmwlapack],
  'link_args': mex_link_args,
  'link_with': core_lib,
  'name_prefix': '',
  'name_suffix': mex_ext,
  'install': true,
  'install_dir': 'matlab' / 'private',
}

mex_targets = []

# Dense Jacobian drivers
foreach name : ['fixpnf', 'fixpqf', 'fixpdf']
  mex_targets += shared_module(name + '_mex',
    files('src' / ('gateway_' + name + '.f08')) + dense_sources,
    kwargs: mex_kwargs,
  )
endforeach

# Sparse Jacobian drivers
foreach name : ['fixpns', 'fixpqs', 'fixpds']
  mex_targets += shared_module(name + '_mex',
    files('src' / ('gateway_' + name + '.f08')) + sparse_sources,
    kwargs: mex_kwargs,
  )
endforeach

# Polynomial system solver
mex_targets += shared_module('polsys1h_mex',
  files('src' / 'gateway_polsys1h.f08') + polsys_sources + matlab_mex_src,
  kwargs: mex_kwargs,
)

# ==================================================================
# Tests
# ==================================================================

matlab_exe = find_program(matlab_root / 'bin' / 'matlab')
src = meson.project_source_root()

foreach t : ['fixpnf', 'fixpqf', 'fixpdf', 'polsys1h', 'sparse']
  test(t, matlab_exe,
    args: ['-batch', 'addpath(\'' + src / 'matlab' + '\',\'' + src / 'test' + '\'); test_' + t],
    depends: mex_targets,
    timeout: 60,
  )
endforeach
