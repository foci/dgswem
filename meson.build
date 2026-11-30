project('dg-swem', ['c', 'cpp', 'fortran'],
        version: '4.0.0',
        default_options: ['buildtype=debugoptimized'],
        meson_version: '>=1.5.0')

add_project_arguments('-DRKSSP',
                      '-DLINUX',
                      '-DSLOPE5',
                      language: 'fortran')

compiler_name = meson.get_compiler('fortran').get_id()
compiler = meson.get_compiler('fortran')
message('Using compiler', compiler_name)

if get_option('precision') == 'double'
  sz = 8
else
  sz = 4
endif 

extra_adcprep_args = []

if compiler_name == 'gcc'
  if get_option('gpu')
    warning(f'GPU not supported for @compiler_name@. Compiling for CPUs instead.')
  endif

  add_project_arguments('-ffixed-line-length-none', language: 'fortran')
  add_project_arguments('-ffree-line-length-none', language: 'fortran')
  if sz == 8
    add_project_arguments('-fdefault-real-8', 
                          '-fdefault-double-8',
                          '-march=native',
                          language: 'fortran')
  endif
  if compiler.version().version_compare('>=10.0.0')
    add_project_arguments('-fallow-argument-mismatch', language: 'fortran')
  endif
  extra_adcprep_args = ['-Wno-incompatible-pointer-types']

elif compiler_name == 'nvidia_hpc'
  add_project_arguments('-Mextend',
                        f'-r@sz@',
                        language: 'fortran')
  if get_option('gpu')
    add_project_arguments('-cuda',
                          '-acc',
                          '-gpu=mem:unified,lineinfo',
                          '-Minfo=accel',
                          language: 'fortran')
    add_project_link_arguments('-cuda',
                               '-acc',
                               '-gpu=mem:unified',
                               language: 'fortran')
  endif
elif compiler_name == 'intel-llvm'
  if get_option('gpu')
    warning(f'GPU not supported for @compiler_name@. Compiling for CPUs instead.')
  endif

  add_project_arguments(f'-r@sz@',
                        '-xHost',
                        '-132',
                        language: 'fortran')
else 
  #Fallback for nonstandard names
  flags = ['-ffree-line-length-none','-ffixed-line-length-none', '-none', f'-r@sz@']
  foreach flag : flags
    if compiler.has_argument(flag)
      add_project_arguments(flag, language: 'fortran')
    endif
  endforeach
endif

# Get hostname
hostname_cmd = run_command('hostname',  check: true)
hostname = hostname_cmd.stdout().strip()

netcdf_dep = [dependency('netcdf', language: 'fortran', 
                                                    required: get_option('netcdf')),
                        dependency('netcdf', language: 'c',
                                                    required: get_option('netcdf'))]  

  # Temporary fix for netcdf pkg-config bug on TACC systems,
  # skip netcdf test program
if get_option('netcdf').enabled()
  if not hostname.contains('tacc.utexas.edu')
	compiler.run(
	'''
	PROGRAM netCDF3Test
	  USE NETCDF
	  IMPLICIT NONE
	  INTEGER :: IERR, NCID
	  IERR = NF90_OPEN('test.nc', NF90_NOWRITE, NCID)
	END PROGRAM ''' ,
	required: true,
	dependencies: netcdf_dep)
  endif
endif 

subdir('src')
subdir('prep')

# Serial DGSWEM Main Program
executable('dgswem_serial',
           sources: dg_src + dgswem_src + c_interface_src,
           dependencies: [cpp_dep] + netcdf_dep,
           link_language: 'fortran')

# Parallel DGSWEM Main Program
if get_option('parallel')
  mpi_dep = dependency('mpi', language: 'fortran')
  executable('dgswem', sources: dg_src + dgswem_src + mpi_handlers + c_interface_src,
             dependencies: [mpi_dep] + cpp_dep + netcdf_dep,
             fortran_args: '-DCMPI',
             link_language: 'fortran')
endif

if starpu_dep.found()
  # OpenMP flag differs per compiler: gfortran uses -fopenmp, NVHPC uses -mp,
  # Intel uses -qopenmp
  if compiler_name == 'gcc'
    omp_flag = '-fopenmp'
  elif compiler_name == 'nvidia_hpc'
    omp_flag = '-mp'
  else
    omp_flag = '-qopenmp'
  endif
  fargs = ['-DTASKPAR', omp_flag]
  largs = [omp_flag]
  if get_option('buildtype') == 'debug'
    if compiler_name == 'intel-llvm'
      if compiler.version().version_compare('<2026.1.0')
        error('Intel compiler version must be >= 2026.1.0, for proper TLS debugging')
      endif
      fargs += ['-qopenmp-threadprivate=compat']
      largs += ['-qopenmp-threadprivate=compat']
    endif
  endif  

  executable('dagswem', sources: dg_src + c_interface_src + starpu_layer_src,
             dependencies: [starpu_dep] + cpp_dep + netcdf_dep,
             fortran_args: fargs,
             link_args : largs,
             link_language: 'fortran', 
             link_with: fstarpu_mod_lib)
endif  

executable('adcprep', sources: prep_src,
           dependencies: [metis_dep] + netcdf_dep,
           c_args: extra_adcprep_args,
           link_language: 'fortran',
        ) #have to specify link_language to avoid meson trying to link with C compiler

executable('adcpost',
           sources: post_src,
           dependencies: netcdf_dep,
          link_language: 'fortran')
