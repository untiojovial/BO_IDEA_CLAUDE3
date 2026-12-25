#!/bin/bash
set -e
export DEBIAN_FRONTEND=noninteractive
apt-get update -qq
apt-get install -y -qq --no-install-recommends texlive-latex-base texlive-latex-recommended \
  texlive-latex-extra texlive-fonts-recommended texlive-science lmodern latexmk cm-super
if [ -d BO_IDEA_CLAUDE3 ]; then (cd BO_IDEA_CLAUDE3 && uv sync -q); fi
