project('hompack90-matlab', 'fortran',
        version: '1.1',
        meson_version: '>= 0.56.0',
        default_options: ['buildtype=release', 'fortran_std=legacy'])

fc = meson.get_compiler('fortran')

# ==================================================================
# MATLAB or Octave configuration
# ==================================================================

octave = get_option('octave')

matlab_root = get_option('matlab_root')
if matlab_root == '' and not octave
  error('matlab_root option must be set. Use -Dmatlab_root=/path/to/MATLAB/R2025b (or -Doctave=true for GNU Octave)')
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

if octave
  mex_ext = 'mex'
endif

matlab_lib_dir = matlab_root / 'bin' / matlab_arch

# ==================================================================
# Compiler flags
# ==================================================================

# On Windows, the BLAS and LAPACK symbols exported by the MATLAB libraries have
# no trailing underscore
if host_machine.system() == 'windows' and fc.get_id() == 'gcc' and not octave
  add_project_arguments('-fno-underscoring', language: 'fortran')
endif

# Legacy Fortran standard is set via default_options in project()
# (handles GCC -std=legacy, Intel -stand none, etc. automatically)

# ==================================================================
# MATLAB or Octave libraries
# ==================================================================

if octave
  add_languages('c', native: false)
  mkoctfile = find_program('mkoctfile')

  octave_config = {}
  foreach var : ['OCTAVE_VERSION', 'OCTINCLUDEDIR', 'OCTLIBDIR', 'LIBOCTINTERP']
    octave_config += {var: run_command(mkoctfile, '-p', var, check: true).stdout().strip()}
  endforeach

  # The MEX functions are found in the running Octave when a MEX file is loaded. It
  # is not linked to the Octave libraries, except on Windows where this is required,
  # so that it does not depend on the version of Octave or on its location.
  if host_machine.system() == 'windows'
    # In a separate library since Octave 10
    mex_library = octave_config['OCTAVE_VERSION'].version_compare('>= 10') ? '-loctmex' : octave_config['LIBOCTINTERP']
    octave_link_args = ['-L' + octave_config['OCTLIBDIR'], mex_library]
  elif host_machine.system() == 'darwin'
    octave_link_args = ['-Wl,-undefined,dynamic_lookup']
  else
    octave_link_args = []
  endif

  mex_deps = [
    declare_dependency(
      include_directories: include_directories(octave_config['OCTINCLUDEDIR']),
      link_args: octave_link_args,
    ),
  ]

  # Export mexFunction and the two symbols read by Octave. The other symbols must
  # be hidden: the BLAS and LAPACK routines have the same names as the ones already
  # loaded by Octave, which use 32-bit integers.
  export_file = meson.current_source_dir() / 'src' / 'octave'
  if host_machine.system() == 'linux'
    mex_link_args = ['-Wl,--version-script,' + export_file + '.map']
  elif host_machine.system() == 'darwin'
    mex_link_args = []
    foreach symbol : ['mexFunction', '__octave_mex_soversion__', '__mx_has_interleaved_complex__']
      mex_link_args += '-Wl,-exported_symbol,_' + symbol
    endforeach
  else
    mex_link_args = [export_file + '.def']
  endif
else
  mex_deps = []
  foreach lib : ['mex', 'mx', 'mwblas', 'mwlapack']
    dep = fc.find_library(lib, dirs: matlab_lib_dir)
    # The MATLAB libraries have no SONAME on Linux: linked by their full path, as
    # Meson does for a library found in a directory, they are recorded with this
    # path in the MEX file, which then loads only where MATLAB is installed in the
    # same place.
    if host_machine.system() == 'linux'
      dep = declare_dependency(link_args: ['-L' + matlab_lib_dir, '-l' + lib])
    endif
    mex_deps += dep
  endforeach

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
  # On macOS, GCC adds its own library directories to the search paths of the MEX
  # file, for a runtime which is not looked up when linked statically.
  if host_machine.system() == 'darwin'
    mex_link_args += fc.get_supported_link_arguments('-nodefaultrpaths')
  endif
  if host_machine.system() == 'windows'
    mex_link_args += ['-Wl,-Bstatic,--whole-archive', '-lwinpthread',
                      '-Wl,-Bdynamic,--no-whole-archive']
  endif
endif

# ==================================================================
# Upstream HOMPACK90 (compiled once, warnings suppressed)
# ==================================================================

core_sources = files('f90' / 'src' / 'HOMPACK90.f')

# Octave usually comes with BLAS and LAPACK libraries using 32-bit integers, use
# the routines distributed with HOMPACK90 instead.
if octave
  core_sources += files('f90' / 'src' / 'LAPACK.f')
endif

core_lib = static_library('hompack90_core',
  core_sources,
  fortran_args: ['-w', '-fdefault-integer-8'],
)

# ==================================================================
# Source file groups
# ==================================================================

# MEX API module (Fortran 2008 / ISO_C_BINDING)
mex_api_src = files('src' / 'mex_api.f08')
if octave
  mex_api_src += files('src' / 'octave.c')
endif

dense_sources = mex_api_src + files(
  'src' / 'callback_module.f08',
  'src' / 'callbacks_dense.f08',
)

sparse_sources = mex_api_src + files(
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
  'dependencies': mex_deps,
  'link_args': mex_link_args,
  'link_with': core_lib,
  'link_language': 'fortran',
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
  files('src' / 'gateway_polsys1h.f08') + polsys_sources + mex_api_src,
  kwargs: mex_kwargs,
)

# ==================================================================
# Tests
# ==================================================================

if octave
  test_exe = find_program('octave-cli')
  test_args = ['--norc', '--eval']
else
  test_exe = find_program(matlab_root / 'bin' / 'matlab')
  test_args = ['-batch']
endif
src = meson.project_source_root()

foreach t : ['fixpnf', 'fixpqf', 'fixpdf', 'polsys1h', 'sparse', 'callbacks']
  test(t, test_exe,
    args: test_args + ['addpath(\'' + src / 'matlab' + '\',\'' + src / 'test' + '\'); test_' + t],
    depends: mex_targets,
    timeout: 60,
  )
endforeach
