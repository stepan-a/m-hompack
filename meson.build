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

matlab_release = get_option('matlab_release')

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

matlab_inc_dir = matlab_root / 'extern' / 'include'
matlab_lib_dir = matlab_root / 'bin' / matlab_arch

# ==================================================================
# Compiler flags
# ==================================================================

# MATLAB include path (for fintrf.h, needed by all .F90 sources)
add_project_arguments('-I' + matlab_inc_dir, language: 'fortran')

# MEX API compatibility level (must match what the mex command uses;
# R2017b is the default for all MATLAB versions since R2018a)
add_project_arguments('-DMATLAB_DEFAULT_RELEASE=R2017b', language: 'fortran')

# Fortran MEX requires all default integers to be 64-bit so that
# INTEGER matches mwSize/mwPointer (integer*8) on 64-bit platforms.
if fc.get_id() == 'gcc'
  add_project_arguments('-fdefault-integer-8', language: 'fortran')
elif fc.get_id() == 'intel' or fc.get_id() == 'intel-llvm'
  add_project_arguments('-i8', language: 'fortran')
endif

# Legacy Fortran standard is set via default_options in project()
# (handles GCC -std=legacy, Intel -stand none, etc. automatically)

# ==================================================================
# MATLAB libraries (as proper dependencies so Meson knows all
# symbols are resolved and does not inject -undefined dynamic_lookup
# on macOS, which would clash with GCC collect2's -U flags)
# ==================================================================

libmex     = fc.find_library('mex',      dirs: matlab_lib_dir)
libmx      = fc.find_library('mx',       dirs: matlab_lib_dir)
libmwblas  = fc.find_library('mwblas',   dirs: matlab_lib_dir)
libmwlapack = fc.find_library('mwlapack', dirs: matlab_lib_dir)

# Symbol export via version script / export list
if host_machine.system() == 'linux'
  version_map = matlab_root / 'extern' / 'lib' / matlab_arch / 'fortran_exportsmexfileversion.map'
  mex_link_args = ['-Wl,--version-script,' + version_map]
elif host_machine.system() == 'darwin'
  version_map = matlab_root / 'extern' / 'lib' / matlab_arch / 'fortran_exportsmexfileversion.map'
  mex_link_args = ['-Wl,-exported_symbols_list,' + version_map]
else
  mex_link_args = []
endif

# ==================================================================
# MATLAB API version stub (generated from template)
# ==================================================================

version_conf = configuration_data()
version_conf.set('MATLAB_RELEASE_HEX', matlab_release)

version_f = configure_file(
  input: 'src' / 'fortran_mexapi_version.F.in',
  output: 'fortran_mexapi_version.F',
  configuration: version_conf,
)

# ==================================================================
# Upstream HOMPACK90 (compiled once, warnings suppressed)
# ==================================================================

core_lib = static_library('hompack90_core',
  files('f90' / 'src' / 'HOMPACK90.f'),
  fortran_args: ['-w'],
)

# ==================================================================
# Source file groups
# ==================================================================

dense_sources = files(
  'src' / 'callback_module.F90',
  'src' / 'callbacks_dense.F90',
) + [version_f]

sparse_sources = files(
  'src' / 'callback_module.F90',
  'src' / 'callbacks_sparse.F90',
) + [version_f]

polsys_sources = files(
  'src' / 'callbacks_polsys.f',
) + [version_f]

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
    files('src' / ('gateway_' + name + '.F90')) + dense_sources,
    kwargs: mex_kwargs,
  )
endforeach

# Sparse Jacobian drivers
foreach name : ['fixpns', 'fixpqs', 'fixpds']
  mex_targets += shared_module(name + '_mex',
    files('src' / ('gateway_' + name + '.F90')) + sparse_sources,
    kwargs: mex_kwargs,
  )
endforeach

# Polynomial system solver
mex_targets += shared_module('polsys1h_mex',
  files('src' / 'gateway_polsys1h.F90') + polsys_sources,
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
