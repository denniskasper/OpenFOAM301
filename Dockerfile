# Copyright (C) 2021-2026 Dennis Kasper
# SPDX-License-Identifier: GPL-3.0-or-later

FROM ubuntu:24.04

ENV LANG=C.UTF-8

RUN : \
  && apt-get update \
  && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
  ca-certificates \
  wget \
  make \
  sudo \
  gnuplot \
  && rm -rf /var/lib/apt/lists/*

# the image comes with a user "ubuntu", which has the ID 1000 that foam should get
RUN : \
  && userdel --remove ubuntu \
  && useradd --user-group --create-home --shell /bin/bash foam \
  && echo "foam ALL=(ALL) NOPASSWD:ALL" >> /etc/sudoers

RUN : \
  && wget -O /etc/apt/trusted.gpg.d/openfoam.asc https://dl.openfoam.org/gpg.key \
  && echo "deb http://dl.openfoam.org/ubuntu noble main" > /etc/apt/sources.list.d/openfoam.list \
  && echo 'Acquire::Retries "5";' > /etc/apt/apt.conf.d/80retries \
  && apt-get update \
  && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
  openfoam14 \
  paraview \
  && rm -rf /var/lib/apt/lists/* \
  && echo "source /opt/openfoam14/etc/bashrc" >> ~foam/.bashrc

# the start script adds the group of the graphics card, which has no name in the image
RUN : \
  && sed -i 's/$(groups)/$(groups 2>\/dev\/null)/' /etc/bash.bashrc

COPY --chown=foam ./applications /home/foam/applications

USER foam

# the OpenFOAM 14 bashrc needs bash
SHELL ["/bin/bash", "-c"]

RUN : \
  && . /opt/openfoam14/etc/bashrc \
  && wmake libso /home/foam/applications/momentumTransportModels/SpalartAllmarasBCM \
  && wmake /home/foam/applications/solvers/incompressible/adjointLaplace \
  && wmake /home/foam/applications/solvers/incompressible/adjointSpalartAllmaras
