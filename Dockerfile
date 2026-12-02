FROM ubuntu:24.04

RUN apt-get update && apt-get install -y \
    g++ cmake make pkg-config libcdd-dev libeigen3-dev libgtest-dev

WORKDIR /app

COPY . .

ARG HPOLYTOPE_USE_GMP=OFF
RUN cmake -S . -B build -DBUILD_TESTING=ON -DHPOLYTOPE_USE_GMP="${HPOLYTOPE_USE_GMP}" \
    && cmake --build build --parallel 2

CMD ["ctest", "--test-dir", "build", "--output-on-failure", "--no-tests=error"]
