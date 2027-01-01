from setuptools import setup, find_packages

setup(
    name="huboak",
    version="0.2.1",
    description="Order-preserving, Anchored, Knot-based (OAK) quantile normalizations and reproducible benchmarks",
    long_description=open("README.md", encoding="utf-8").read() if __import__("os").path.exists("README.md") else "",
    long_description_content_type="text/markdown",
    author="Andre Carl Oak",
    author_email="carl_oak@users.noreply.github.com",
    url="https://github.com/Carl0000oak/huboak",
    packages=find_packages(),
    install_requires=["numpy>=1.20", "scipy>=1.7"],
    python_requires=">=3.9",
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
        "Topic :: Scientific/Engineering :: Mathematics",
    ],
)
