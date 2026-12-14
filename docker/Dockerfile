FROM mambaorg/micromamba:latest

ARG MAMBA_DOCKERFILE_ACTIVATE=1

RUN micromamba install -y -n base -c conda-forge \
        geant4 \
        cmake \
        ninja \
        cxx-compiler \
    && micromamba clean --all --yes \
    && rm -rf \
        /opt/conda/share/Geant4*/data/NDL* \
        /opt/conda/share/Geant4*/data/G4NDL* \
        /opt/conda/share/Geant4*/data/TENDL* \
        /opt/conda/share/Geant4*/data/G4TENDL* \
        /opt/conda/share/Geant4*/data/PARTICLEXS* \
        /opt/conda/share/Geant4*/data/G4PARTICLEXS* \
        /opt/conda/share/Geant4*/data/ABLA* \
        /opt/conda/share/Geant4*/data/G4ABLA* \
        /opt/conda/share/Geant4*/data/INCL* \
        /opt/conda/share/Geant4*/data/G4INCL* \
        /opt/conda/share/Geant4*/data/CHANNELING* \
        /opt/conda/share/Geant4*/data/RealSurface* \
        /opt/conda/share/Geant4*/data/SAIDDATA*

ENV HOME=/tmp
WORKDIR /workspace
