# from distutils.core import setup, Extension
from setuptools import setup, Extension
# from distutils.extension import Extension
import os
import subprocess
import sys
import glob
import shutil
import fcntl
import hashlib
import shlex
from pathlib import Path
from tempfile import TemporaryDirectory

# from distutils.command.install import install
from setuptools.command.install import install
#import numpy
#from Cython.Distutils import build_ext
#import requests


def import_error_message(package):
    print("You need to install cython before running setup.py")
    print("Run 'pip install {}'".format(package))
    print("       or")
    print("'apt-get install {}' (if using a debian-based linux OS)".format(package))
    print("       or")
    print("'conda install {}' (if you use anaconda python)".format(package))


try:
    from Cython.Distutils import build_ext
except ImportError:
    import_error_message('cython')
    sys.exit()

try:
    import numpy
except ImportError:
    import_error_message('numpy')
    sys.exit()

"""
Below are some default values, which the user may change
"""
# Starting wavelength (in nm) to use for the binary line list
#  TelluricFitter will not be able to generate lines with lower wavelengths!
wavestart = 300


#Ending wavelength (in nm) to use for the binary line list
#  TelluricFitter will not be able to generate lines with higher wavelengths!
waveend = 5000


#The number of running directories for LBLRTM. We need more
#  than one so that we can run multiple instances of
#  TelluricFitter at once without overwriting input files
num_rundirs = 2 * os.cpu_count() # two times the number of your cpu threads

TELFIT_ROOT = Path.home() / '.TelFit'
CURRENT_PROFILE = TELFIT_ROOT / 'current'
DEFAULT_PROFILE = TELFIT_ROOT / 'profiles' / 'lblrtm-12.17_lnfl-3.2_aer-3.9'
AER_LINE_FILE = Path('aer_v_3.9/line_file/aer_v_3.9')
AER_ARCHIVE_URL = 'https://zenodo.org/api/records/18881607/files/aer_v_3.9.tgz/content'
AER_ARCHIVE_MD5 = '2364f426c98eb21de820a5e704a791c5'
RUNTIME_DATA = ('runlblrtm_v3.sh', 'MIPAS_atmosphere_profile', 'ParameterFile', 'TAPE5')

# Both variables select a manually staged build. A runtime-only setting can
# point to current, which must never be used as a destination for a new build.
STAGED_LINE_FILE = os.environ.get('TELFIT_LINE_FILE')
TELLURICMODELING = os.environ.get('TELLURICMODELING') if STAGED_LINE_FILE else None


def require_tools(names):
    missing = [name for name in names if shutil.which(name) is None]
    if missing:
        raise SystemExit('Install the native build tools and try again. Missing: '
                         + ', '.join(missing))


def stage_default_profile(profile):
    for name, tag, git_options in (
        ('lblrtm', 'v12.17', []),
        ('lnfl', 'v3.2', ['-c', 'url.https://github.com/.insteadOf=git@github.com:']),
    ):
        destination = profile / name
        if destination.exists():
            continue
        require_tools(['git'])
        with TemporaryDirectory(dir=profile) as staging:
            source = Path(staging) / name
            subprocess.check_call(['git', *git_options, 'clone', '--recursive',
                                   '--branch', tag, f'https://github.com/AER-RC/{name.upper()}.git',
                                   str(source)])
            source.rename(destination)

    if not (profile / AER_LINE_FILE).is_file():
        require_tools(['curl', 'tar'])
        with TemporaryDirectory(dir=profile) as staging:
            archive = Path(staging) / 'aer_v_3.9.tgz'
            subprocess.check_call(['curl', '-fL', '--retry', '3', '-o', str(archive), AER_ARCHIVE_URL])
            checksum = hashlib.md5()
            with archive.open('rb') as stream:
                for chunk in iter(lambda: stream.read(1024 * 1024), b''):
                    checksum.update(chunk)
            if checksum.hexdigest() != AER_ARCHIVE_MD5:
                raise SystemExit('AER 3.9 download checksum mismatch. Run the build again.')
            subprocess.check_call(['tar', '-xzf', str(archive), '-C', staging])
            if not (Path(staging) / AER_LINE_FILE).is_file():
                raise SystemExit('The AER 3.9 archive is missing its line file.')
            name = AER_LINE_FILE.parts[0]
            (Path(staging) / name).rename(profile / name)


def GetCompilerString():
    """
    The following function determines what the operating system is,
      and which fortran compiler to use for compiling lnfl and lblrtm.
      It returns the string that the makefiles for lnfl and lblrtm
      need.

      NOTE: This should all work for linux or Mac OSX, but NOT Windows!!
    """
    #First, get the operating system
    p = sys.platform
    if "linux" in p:
        output = "linux"
    elif "darwin" in p:
        output = "osx"
    else:
        raise OSError("Unrecognized operating system: %s" % p)

    #Next, find the fortran compiler to use
    compilers = ["gfortran",
                 "ifort",
                 "g95"]
    comp_strs = ["GNU",
                 "INTEL",
                 "G95"]
    found = False
    for i in range(len(compilers)):
        compiler = compilers[i]
        try:
            subprocess.check_call([compiler, '--version'], stdout=subprocess.DEVNULL)
            found = True
        except (OSError, subprocess.CalledProcessError):
            found = False
        if found:
            break
    if not found:
        raise OSError("No Fortran compiler found. Install gfortran or Intel ifort and make it available on PATH.")
    else:
        output = output + comp_strs[i] + "sgl"
    return output


def MakeTAPE3(directory, line_file, lowfreq, highfreq, filename='TAPE3'):
    """Generate the binary line tape and publish it after LNFL completes."""
    lnfl = next(path for path in directory.glob('lnfl_v*')
                if path.is_file() and os.access(path, os.X_OK))
    log_name = 'lnfl_run.log' if filename == 'TAPE3' else f'lnfl_{filename}.log'
    log_path = directory / log_name
    print(f'Generating TAPE3 with LNFL. See {log_path} for progress.', flush=True)
    with TemporaryDirectory(dir=directory) as staging:
        stage = Path(staging)
        (stage / 'TAPE5').write_text(
            '$ TAPE5 file for LNFL, generated by setup.py\n'
            f'{lowfreq:10.3f}{highfreq:10.3f}\n'
            '1111111111111111111111111111111111111111'
        )
        (stage / 'TAPE1').symlink_to(line_file.resolve())
        with log_path.open('w') as log:
            subprocess.check_call([str(lnfl)], stdout=log, stderr=subprocess.STDOUT, cwd=stage)
        tape = stage / 'TAPE3'
        if not tape.is_file() or tape.stat().st_size == 0:
            raise SystemExit(f'LNFL did not generate TAPE3. See {log_path}.')
        tape.replace(directory / filename)


def MakeLBLRTM(profile, line_file, make_str):
    """Build the staged sources and create this profile's runtime files."""
    if not line_file.is_file() or line_file.stat().st_size == 0:
        raise SystemExit(f'TELFIT_LINE_FILE must point to the extracted ASCII line file: {line_file}')
    for source in ('lnfl', 'lblrtm'):
        makefile = profile / source / 'build' / f'make_{source}'
        if not makefile.is_file():
            raise SystemExit(f'Missing staged source: {makefile}. Check TELLURICMODELING.')
    modeling_dir = str(profile) + '/'

    make_args = [make_str]
    if 'GNU' in make_str:
        # Keep four-byte records and single precision for TelFit's binary reader.
        # Named AER targets replace FCFLAG in a recursive make; call all directly.
        platform = 'OS_X' if sys.platform == 'darwin' else 'linux'
        make_args = ['all', 'P_TYPE=sgl', 'FC_TYPE=gnu', 'PLTFRM=' + platform,
                     'FC=gfortran', 'FCFLAG=-frecord-marker=4 -std=legacy',
                     'UTIL_FILE=util_gfortran.f90']
    subprocess.check_call(["make", "-f", "make_lnfl"] + make_args,
                          cwd="{}lnfl/build".format(modeling_dir))
    lblrtm_build = "{}lblrtm/build".format(modeling_dir)
    netcdf_flags = []
    if os.path.isfile(os.path.join(lblrtm_build, 'addlibs.inc')) and shutil.which('nf-config'):
        fortran_lib = subprocess.check_output(['nf-config', '--prefix'], text=True).strip() + '/lib'
        netcdf_flags = ['NCL=' + fortran_lib,
                        'NCI=' + subprocess.check_output(['nf-config', '--includedir'], text=True).strip()]
        netcdf_libs = ''
        if shutil.which('nc-config'):
            netcdf_libs = subprocess.check_output(['nc-config', '--libs'], text=True).strip()
        if sys.platform.startswith('linux'):
            # -L locates the libraries at link time. Record their directories
            # for the Linux loader too, including libraries installed in Conda.
            library_dirs = [fortran_lib]
            library_dirs.extend(flag[2:] for flag in shlex.split(netcdf_libs)
                                if flag.startswith('-L') and len(flag) > 2)
            runtime_flags = ' '.join(shlex.quote(f'-Wl,-rpath,{path}')
                                     for path in dict.fromkeys(library_dirs))
            netcdf_libs = f'{netcdf_libs} {runtime_flags}'.strip()
        if netcdf_libs:
            netcdf_flags.append('ADDLIB=' + netcdf_libs)
    subprocess.check_call(["make", "-f", "make_lblrtm"] + make_args + netcdf_flags,
                          cwd=lblrtm_build)

    #Generate a TAPE3, if necessary.
    tape3 = profile / 'lnfl' / 'TAPE3'
    if not tape3.is_file() or tape3.stat().st_size == 0:
        MakeTAPE3(tape3.parent, line_file, 1e7 / waveend, 1e7 / wavestart)

    #Make run directories with all of the relevant files/scripts/etc.
    # THIS MAY NOT WORK IF PIP DOESN'T HAVE DATA WHERE I THINK IT WILL BE!
    for i in range(1, num_rundirs + 1):
        directory = "{}rundir{}".format(modeling_dir, i)
        print(u"Making {0:s}".format(directory))
        Path(directory, 'OutputModels').mkdir(parents=True, exist_ok=True)
        for fname in RUNTIME_DATA:
            subprocess.check_call(["cp", "data/{0:s}".format(fname), u"{0:s}/".format(directory)])

        if "TAPE3" in os.listdir(directory):
            subprocess.check_call(["rm", "%s/TAPE3" % directory])
        subprocess.check_call(["ln", "-s", u"{0:s}/lnfl/TAPE3".format(modeling_dir),
                               u"{0:s}/TAPE3".format(directory)])

        lblrtm_dir = "{}lblrtm".format(modeling_dir)
        lblrtm_ex = [f for f in os.listdir(lblrtm_dir) if f.startswith("lblrtm_v")
                     and os.path.isfile(os.path.join(lblrtm_dir, f))
                     and os.access(os.path.join(lblrtm_dir, f), os.X_OK)][0]
        if "lblrtm" in os.listdir(directory):
            subprocess.check_call(["rm", u"{0:s}/lblrtm".format(directory)])
        subprocess.check_call(["ln", "-s", "{0:s}/lblrtm/{1:s}".format(modeling_dir, lblrtm_ex),
                               u"{0:s}/lblrtm".format(directory)])

        # LBLRTM >=12.14 reads the water continuum from a runtime data file.
        continuum = os.path.join(lblrtm_dir, 'data', 'absco-ref_wv-mt-ckd.nc')
        if os.path.isfile(continuum):
            shutil.copy2(continuum, directory)

    return


def check_profile(profile):
    """Check that the native executable can generate a transmission tape."""
    with TemporaryDirectory(dir=profile) as staging:
        shutil.copy2('data/TAPE5', staging)
        shutil.copy2(profile / 'rundir1' / 'absco-ref_wv-mt-ckd.nc', staging)
        for name in ('TAPE3', 'lblrtm'):
            (Path(staging) / name).symlink_to(profile / 'rundir1' / name)
        output = subprocess.run(['./lblrtm'], cwd=staging, capture_output=True, text=True)
        tape = Path(staging) / 'TAPE12'
        if output.returncode or not tape.is_file() or not tape.stat().st_size:
            raise SystemExit('LBLRTM could not generate a transmission tape:\n'
                             + output.stdout + output.stderr)


def prepare_profile():
    if STAGED_LINE_FILE and not TELLURICMODELING:
        raise SystemExit('Set TELLURICMODELING to the root of the staged TelFit profile.')
    if STAGED_LINE_FILE:
        profile = Path(TELLURICMODELING).expanduser().resolve()
        line_file = Path(STAGED_LINE_FILE).expanduser()
    else:
        profile = DEFAULT_PROFILE
        line_file = profile / AER_LINE_FILE
    profile.mkdir(parents=True, exist_ok=True)
    # The direct build and the pip wheel build both use this hook.
    with (profile / '.build.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if STAGED_LINE_FILE:
            require_tools(['make'])
            MakeLBLRTM(profile, line_file, GetCompilerString())
            return

        marker = profile / '.build-complete'
        runtime_files = (*RUNTIME_DATA, 'TAPE3', 'lblrtm', 'absco-ref_wv-mt-ckd.nc')
        ready = all((profile / f'rundir{i}' / name).is_file()
                    for i in range(1, num_rundirs + 1) for name in runtime_files)
        ready = ready and (profile / 'rundir1' / 'TAPE3').stat().st_size > 0
        # A failed smoke test leaves populated run directories without a marker.
        # Retry the native build so it can relink against the current libraries.
        if not ready or not marker.is_file():
            if marker.is_file():
                marker.unlink()
            require_tools(['make', 'nc-config', 'nf-config'])
            make_str = GetCompilerString()
            stage_default_profile(profile)
            MakeLBLRTM(profile, line_file, make_str)
            check_profile(profile)
            marker.touch()
        else:
            print(f'Using existing TelFit profile: {profile}')

        # Build a reusable tape for the IGRINS H and K bands. The bounds
        # 3800-7800 cm^-1 correspond to about 1.28-2.63 microns. A smaller
        # tape lets LBLRTM read fewer lines from the same AER database.
        # Keep the full tape for requests that fall outside the compact
        # tape's usable range. See the endpoint margin in _run_lblrtm().
        compact = profile / 'lnfl' / 'TAPE3_3800-7800'
        if not compact.is_file() and line_file.is_file():
            MakeTAPE3(compact.parent, line_file, 3800, 7800, compact.name)

        if not CURRENT_PROFILE.is_symlink() and not CURRENT_PROFILE.exists():
            CURRENT_PROFILE.symlink_to(profile.relative_to(TELFIT_ROOT), target_is_directory=True)


class CustomBuildExtCommand(build_ext):
    def run(self):
        build_ext.run(self)
        prepare_profile()


class OnlyInstall(install):
    def run(self):
        install.run(self)


requires = ['matplotlib',
            'numpy>=1.6',
            'scipy>=0.13',
            'astropy>=0.2',
            'lockfile',
            'synphot',
            'fortranformat<1.0',
            'cython',
            'requests']

example_files = []
example_root = Path(TELLURICMODELING).expanduser() if TELLURICMODELING else DEFAULT_PROFILE
for d in glob.glob(os.path.join('examples', '*')):
    files = [f for f in glob.glob(os.path.join(d, '*'))]
    example_files.append((str(example_root / d), files))

data_files = [('', ['data/MIPAS_atmosphere_profile',
                        'data/ParameterFile',
                        'data/TAPE5',
                        'data/runlblrtm_v3.sh'])]
data_files.extend(example_files)


setup(name='TelFit',
      version='1.4.0',
      author='Kevin Gullikson',
      author_email='kgulliks@astro.as.utexas.edu',
      url="https://telfit.readthedocs.io/",
      description='A package to fit the telluric absorption in astronomical spectra.',
      license='The MIT License: http://www.opensource.org/licenses/mit-license.php',
      classifiers = [
        'Development Status :: 5 - Production/Stable',
        'Intended Audience :: Developers',
        'Operating System :: OS Independent',
        'License :: OSI Approved :: MIT License',
        'Programming Language :: Python :: 3.7',],
      py_modules=['TelluricFitter',
                  'MakeModel',
                  'DataStructures',
                  'MakeTape5'],
      packages=['telfit'],
      ext_modules=[Extension("FittingUtilities", ["src/FittingUtilities.pyx"],
                             include_dirs=[numpy.get_include()],
                             extra_compile_args=["-O3", "-funroll-loops"]),
      ],
      cmdclass={'build_ext': CustomBuildExtCommand,
                'FittingUtilities': build_ext,
                'SkipLBL': OnlyInstall},
      data_files=data_files,
      install_requires=requires,
      setup_requires=['cython', 'requests', 'numpy>=1.6'],
      package_dir={'': 'src'}
)
