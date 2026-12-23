import hashlib
from http.client import HTTPException
import os
import tempfile
from urllib.request import urlopen
from setuptools import setup, find_packages
from setuptools.command.develop import develop
from setuptools.command.sdist import sdist
from setuptools.command.build_py import build_py
import versioneer

requires = [
    'numpy>=1.18.1',
    'pyjnius>=1.2.1',
    'matplotlib>=3.1.2',
    'networkx>=2.4',
    'scipy>=1.4.1',
    'scikit-image>=0.19.2',
    'scikit-learn>=0.21.1',
    'tifffile>=2023.3.15',
    'zarr>=2.11.3',
    'blessed>=1.17',
]


VERSION = versioneer.get_version()
DESCRIPTION = ('Alignment by Simultaneous Harmonization of Layer/Adjacency '
               'Registration')
LONG_DESCRIPTION='''

ASHLAR: Alignment by Simultaneous Harmonization of Layer/Adjacency Registration

Ashlar implements efficient combined stitching and registration of multi-channel
image mosaics collected using the Tissue-CycIF microscopy protocol [1]_. Although
originally developed for CycIF, it may also be applicable to other tiled and/or
cyclic imaging approaches. The package offers both a command line script for the
most common use cases as well as an API for building more specialized tools.

.. [1] Tissue-CycIF is multi-round immunofluorescence microscopy on large fixed
   tissue samples. See https://doi.org/10.1101/151738 for details.

'''
AUTHOR = 'Jeremy Muhlich'
AUTHOR_EMAIL = 'jeremy_muhlich@hms.harvard.edu'
LICENSE = 'MIT License'
HOMEPAGE = 'https://github.com/sorgerlab/ashlar'

BIOFORMATS_VERSION = '8.5.0'
BIOFORMATS_JAR_URLS = (
    f'https://downloads.openmicroscopy.org/bio-formats/{BIOFORMATS_VERSION}'
    '/artifacts/bioformats_package.jar',
    f'https://github.com/ome/bioformats/releases/download/v{BIOFORMATS_VERSION}'
    '/bioformats_package.jar',
)
BIOFORMATS_JAR_SHA256 = 'c6e60665d53a334b66e4d635340151f403dfe57a64704c573dd4c03b873befb9'

def download_bioformats():
    print("Ensuring latest bioformats is present:")
    dist_root = os.path.abspath(os.path.dirname(__file__))
    jar_dir = os.path.join(dist_root, 'ashlar', 'jars')
    lt_jar_path = os.path.join(jar_dir, 'bioformats_package.jar')
    os.makedirs(jar_dir, exist_ok=True)
    try:
        with open(lt_jar_path, 'rb') as f:
            existing_sha256 = hashlib.sha256(f.read()).hexdigest()
            if existing_sha256 == BIOFORMATS_JAR_SHA256:
                print("    Up to date!")
                return
    except IOError:
        pass
    failures = []
    for url in BIOFORMATS_JAR_URLS:
        print(f"    Downloading BioFormats from {url} ...")
        try:
            with urlopen(url, timeout=30) as response:
                content = response.read()
        except (OSError, HTTPException) as exc:
            failures.append(f"{url}: {exc}")
            continue
        if hashlib.sha256(content).hexdigest() != BIOFORMATS_JAR_SHA256:
            failures.append(f"{url}: SHA-256 mismatch")
            continue

        # Never expose a partial or unverified JAR to another build.
        with tempfile.TemporaryDirectory(dir=jar_dir) as tmp:
            staged = os.path.join(tmp, 'bioformats_package.jar')
            with open(staged, 'wb') as f:
                f.write(content)
            os.replace(staged, lt_jar_path)
        return

    raise RuntimeError(
        "Could not download a verified bioformats_package.jar:\n"
        + "\n".join(failures)
    )

# Define some distutils command subclasses for a few key commands to trigger
# downloading the BioFormats JAR before they run.

class PreDevelop(develop):
    def run(self):
        download_bioformats()
        develop.run(self)

class PreSdist(sdist):
    def run(self):
        download_bioformats()
        sdist.run(self)

class PreBuildPy(build_py):
    def run(self):
        download_bioformats()
        build_py.run(self)

cmdclass = {
    'develop': PreDevelop,
    'sdist': PreSdist,
    'build_py': PreBuildPy,
}

setup(
    name='ashlar',
    version=VERSION,
    description=DESCRIPTION,
    long_description=LONG_DESCRIPTION,
    long_description_content_type='text/x-rst',
    cmdclass=versioneer.get_cmdclass(cmdclass),
    packages=find_packages(),
    include_package_data=True,
    install_requires=requires,
    entry_points={
        'console_scripts': [
            'ashlar=ashlar.scripts.ashlar:main',
            'preview_slide=ashlar.scripts.preview_slide:main',
            'make_alignment_movie=ashlar.scripts.make_alignment_movie:main'
        ]
    },
    classifiers=[
        'Development Status :: 5 - Production/Stable',
        'Intended Audience :: End Users/Desktop',
        'Intended Audience :: Science/Research',
        'License :: OSI Approved :: %s' % LICENSE,
        'Natural Language :: English',
        'Operating System :: OS Independent',
        'Programming Language :: Python :: 3',
        'Topic :: Scientific/Engineering :: Visualization'
    ],
    author=AUTHOR,
    author_email=AUTHOR_EMAIL,
    license=LICENSE,
    url=HOMEPAGE,
    download_url='%s/archive/v%s.tar.gz' % (HOMEPAGE, VERSION),
    keywords=['scripts', 'microscopy', 'registration', 'stitching'],
    zip_safe=False,
)
