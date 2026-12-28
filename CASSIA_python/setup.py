from setuptools import find_packages, setup
from setuptools.command.build_py import build_py as _build_py


class BuildPyExcludingPrivateModules(_build_py):
    """Keep local benchmark helpers out of public Python distributions."""

    _private_modules = {
        ("CASSIA", "LLM_evaluation_test"),
        ("CASSIA", "run_full_test"),
    }

    def find_package_modules(self, package, package_dir):
        # build_py collects modules per package here when packages= is used.
        return [
            module
            for module in super().find_package_modules(package, package_dir)
            if (module[0], module[1]) not in self._private_modules
        ]

setup(
    name="CASSIA",
    version="1.4.3",
    packages=find_packages(),
    package_data={
        'CASSIA': [
            'data/*.csv',
            'data/*.json',
            'data/*.md',
            'cli/*.md',
            'cli/agent/*.md',
            'cli/agent/*.R',
            'agents/reference_agent/references_brain/**/*.md',
            'comparison/model_config.json',
        ],
    },
    include_package_data=True,  # This tells setuptools to include package_data
    cmdclass={"build_py": BuildPyExcludingPrivateModules},
    zip_safe=False,
    install_requires=[
        "numpy>=1.21.0",
        "pandas>=1.3.0",
        "openai>=2.0.0",
        "anthropic>=0.125.0",
        "requests>=2.25.0",
        "matplotlib>=3.3.0",
        "seaborn>=0.11.0",
        "mygene>=3.2.0",
    ],
    entry_points={
        "console_scripts": [
            "cassia=CASSIA.cli:main",
        ],
    },
    author="Elliot Yixuan Xie",
    author_email="xie227@wisc.edu",
    description="CASSIA (Cell type Annotation using Specialized System with Integrated AI) is a Python package for automated cell type annotation in single-cell RNA sequencing data using large language models.",
    long_description=open("README.md").read(),
    long_description_content_type="text/markdown",
    url="https://github.com/ElliotXie/CASSIA",
    license="MIT",
    license_files=["LICENSE"],
    classifiers=[
        "Development Status :: 3 - Alpha",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Programming Language :: Python :: 3.13",
    ],
    python_requires=">=3.9",
)
