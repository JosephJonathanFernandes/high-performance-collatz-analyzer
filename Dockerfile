FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    cmake \
    git \
    python3 \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /workspace
COPY . /workspace

RUN cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j

CMD ["bash", "-c", "bash scripts/reproduce_all.sh --verify && python3 scripts/phase3_scientific_audit.py && python3 scripts/full_audit.py"]
