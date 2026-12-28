# OpenModelica + Modelica Standard Library 4.0.0 + OpenIPSL, with python3/numpy for the run scripts.
FROM openmodelica/openmodelica:v1.24.4-minimal
RUN apt-get update && apt-get install -y --no-install-recommends python3 python3-numpy git ca-certificates && rm -rf /var/lib/apt/lists/*
RUN printf 'installPackage(Modelica, "4.0.0+maint.om", exactMatch=false); getErrorString();\n' > /tmp/i.mos && omc /tmp/i.mos && ls -R /root/.openmodelica/libraries | head -5
ARG OPENIPSL_REF=v3.0.1
RUN git clone --depth 1 --branch ${OPENIPSL_REF} https://github.com/OpenIPSL/OpenIPSL.git /opt/OpenIPSL && cd /opt/OpenIPSL && git log -1 --format='%H %cd' > /opt/OpenIPSL.version
