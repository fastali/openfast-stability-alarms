ARG ENGINE=openfast-alarm-engine:4.2.1
FROM ${ENGINE}
WORKDIR /opt/experiment
COPY src/experiment.py src/analysis_pipeline.py model/model.sha256 ./
COPY model/ ./model/
COPY tests/ ./tests/
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR=/tmp/matplotlib HOME=/tmp
RUN cd /opt/experiment/model && sha256sum -c ../model.sha256
RUN python3 -m unittest discover -s tests -v
USER 1000:1000
ENTRYPOINT ["python3","/opt/experiment/experiment.py"]
