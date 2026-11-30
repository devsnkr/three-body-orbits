# Воспроизводимая среда для проверки компьютерных доказательств проекта.
# Сборка (из корня проекта):  docker build -f artifact/Dockerfile -t threebody-cap .
# Быстрая проверка:           docker run --rm threebody-cap ./artifact/reproduce.sh quick
# Полная проверка (часы):     docker run --rm threebody-cap ./artifact/reproduce.sh full
FROM ubuntu:24.04
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
      build-essential cmake git ca-certificates pkg-config libmpfr-dev libgmp-dev libboost-dev \
      python3 python3-numpy python3-scipy python3-pip && rm -rf /var/lib/apt/lists/* \
 && pip3 install --break-system-packages python-flint==0.9.0

# CAPD::DynSys на закреплённом коммите (тот же, что в основной работе)
ARG CAPD_COMMIT=03dc5628203334b214bb7d9fd63788a175521005
RUN git init /opt/CAPD && cd /opt/CAPD \
 && git remote add origin https://github.com/CAPDGroup/CAPD.git \
 && git fetch --depth 1 origin ${CAPD_COMMIT} && git checkout FETCH_HEAD \
 && mkdir build && cd build \
 && cmake .. -DCAPD_INTERVAL_TYPE=NATIVE -DCAPD_ENABLE_MULTIPRECISION=ON -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_CXX_FLAGS="-ffp-contract=off" \
 && make -j"$(nproc)"

WORKDIR /work
COPY code ./code
COPY results ./results
COPY artifact ./artifact
COPY data ./data
COPY report/generated ./report/generated
RUN cd code/capd && make clean CAPD_BUILD=/opt/CAPD/build && make CAPD_BUILD=/opt/CAPD/build rounding_test prove_orbit prove_mp
CMD ["./artifact/reproduce.sh", "quick"]
