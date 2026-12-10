# smol (the CPU simulator and its tools) in a container.
#
#   docker build -t smol .
#   mkdir -p run
#   docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/run:/work" smol smol run /opt/smol/designs/base.conf
#
# The GPU version (smol-gpu) is not built here: it needs an NVIDIA GPU and the CUDA toolkit.

FROM rust:1-slim-bookworm AS build
WORKDIR /src
COPY . .
RUN cargo build --release --locked -p smol

FROM debian:bookworm-slim
RUN apt-get update && apt-get install -y --no-install-recommends python3 && rm -rf /var/lib/apt/lists/*
COPY --from=build /src/target/release/smol /src/target/release/smol-react /src/target/release/smol-pairprob \
     /src/target/release/smol-selfcopy /src/target/release/smol-search /src/target/release/smol-codon /usr/local/bin/
COPY designs /opt/smol/designs
COPY tools /opt/smol/tools
WORKDIR /work
CMD ["smol"]
