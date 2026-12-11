# TRIDENT — lightweight standalone image for the `decide` CLI.
# The decision path only needs numpy/pandas; torch and the other heavy
# optional dependencies are intentionally excluded to keep the image small.
FROM python:3.11-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1

RUN pip install --no-cache-dir "numpy>=1.21" "pandas>=1.3"

WORKDIR /app
COPY . /app
RUN pip install --no-cache-dir --no-deps .

# Bundled sample so reviewers can run a one-command trial without preparing data.
RUN mkdir -p /sample
COPY examples/sample_expression.csv /sample/sample_expression.csv

# Mount the host working directory at /data to read input and write output.
WORKDIR /data
ENTRYPOINT ["demos"]
CMD ["--help"]
