from setuptools import setup, find_packages

setup(
    name="RNAloc",
    version="0.3.0",
    author="linyusen, Jiajian Zhou",
    author_email="linyusen1688@gmail.com",
    description="Spatial RNA colocalization analysis utilities",
    long_description=open("README.md", encoding="utf-8").read()
    if __import__("os").path.exists("README.md")
    else "",
    long_description_content_type="text/markdown",
    url="https://github.com/linyusen1688/RNAcola",
    packages=find_packages(),
    include_package_data=True,
    python_requires=">=3.10",
    install_requires=[
        # Core data processing
        "numpy",
        "pandas",
        "scipy",
        "anndata",
        "xarray",
        "spatialdata",
        "spatialdata-plot",
        "shapely",
        "networkx",
        "python-igraph",
        "leidenalg",
        "statsmodels",
        "matplotlib",
        "seaborn",
        "suds-py3",
        "scikit-learn",
        "scikit-image",
        "minisom",
        "tqdm",
    ],
    extras_require={
        "dev": [
            "pytest",
            "black",
            "isort",
            "flake8",
        ],
        "docs": [
            "sphinx",
            "sphinx-rtd-theme",
        ],
    },
    classifiers=[
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
    ],
    entry_points={
        # Register command-line tools here if needed in the future, e.g.:
        # "console_scripts": [
        #     "rnalamp-cli = rnalamp.cli:main",
        # ],
    },
)