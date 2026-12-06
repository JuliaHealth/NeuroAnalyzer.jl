# syntax=docker/dockerfile:1

# Debian trixie (julia:latest is trixie since Julia 1.13)
FROM julia:1.13-trixie

LABEL maintainer="Adam Wysokiński <adam.wysokinski@umed.lodz.pl>"

# system libraries: OpenGL (Mesa software rendering) and a virtual X server for GLMakie,
# git and HDF5 tools; one layer, so that the package lists are never stale
RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        libgl1 libglx-mesa0 libgl1-mesa-dri libgl1-mesa-dev libglu1-mesa-dev freeglut3-dev \
        libxt6 libxrender1 libxext6 \
        xvfb xauth \
        git hdf5-tools && \
    rm -rf /var/lib/apt/lists/*

RUN mkdir -p ~/NeuroAnalyzer ~/.julia/config

# all CPU threads available to the container
ENV JULIA_NUM_THREADS=auto

# NeuroAnalyzer version: git tag (e.g. 0.27.1) or branch of the codeberg.org repository
# (NeuroAnalyzer is not published in the General registry)
ARG NA_REV=main

# install NeuroAnalyzer and load it once: precompilation and download of the resources at
# build time (GLMakie needs an X server: xvfb-run)
RUN xvfb-run -s '-screen 0 1024x768x24' julia -q --color=yes -e \
    'using Pkg; \
     Pkg.add("Revise"); \
     Pkg.add(url = "https://codeberg.org/AdamWysokinski/NeuroAnalyzer.jl", rev = ENV["NA_REV"]); \
     using NeuroAnalyzer'

# load NeuroAnalyzer at startup
RUN printf '%s\n' 'using Revise' 'using NeuroAnalyzer' > /root/.julia/config/startup.jl

# start script: Julia on the display of the host if DISPLAY is set (docker run -e DISPLAY
# with the X11 socket mounted: plots and GUIs are shown on the host), otherwise on a virtual
# X server (plots can be saved to files)
RUN printf '%s\n' \
        '#!/bin/sh' \
        'if [ -n "$DISPLAY" ]; then' \
        '    exec julia -q --color=yes "$@"' \
        'else' \
        '    exec xvfb-run -a -s "-screen 0 1024x768x24" julia -q --color=yes "$@"' \
        'fi' > /usr/local/bin/neuroanalyzer && \
    chmod +x /usr/local/bin/neuroanalyzer

CMD ["neuroanalyzer"]
