from setuptools import setup, find_packages

setup(
    name='Topsicle',
    version='2.0.0',
    packages=find_packages(),
    install_requires=[
        "biopython>=1.75",
        "matplotlib>=3.3.4",
        "numpy>=1.22.4",
        "pandas>=2.2.0",
        "seaborn>=0.11.2"
    ],
    extras_require={
        "fast": ["rapidgzip"],                              # faster reading of .gz files
        "test": ["cython>=0.29.21", "ruptures==1.1.9"],     # for tests/test_fastcore.py
    },
    entry_points={
        'console_scripts': [
            'topsicle = Topsicle.main:main'
        ]
    },
    description="Telomere boundary identification in long read sequencing - Topsicle",
    author="Dr. Jae Young Choi and Linh Nguyen",
    author_email="jaeyoung.choi@ku.edu and nguyen.linh.1010@ku.edu",
    url="https://github.com/jaeyoungchoilab/Topsicle",  
    python_requires='>=3.9',

)
