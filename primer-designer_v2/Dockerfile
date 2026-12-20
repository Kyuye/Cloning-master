# Build environment only. The produced bundle runs offline with no network.
#
# Nothing in this image is shipped to researcher PCs; only `dist/` is.
# The workspace has ZERO crates.io dependencies, so `cargo build --offline`
# succeeds and no package registry is contacted during a build.
FROM rust:1.90-slim-bookworm

# wasm32-unknown-unknown is the only extra component needed. rustup fetches it
# here, at image-build time, where no user sequence data exists.
RUN rustup target add wasm32-unknown-unknown \
 && rustup component add clippy rustfmt

WORKDIR /work

ENV CARGO_HOME=/work/.cargo-home
ENV CARGO_TARGET_DIR=/work/target

CMD ["/bin/bash"]
