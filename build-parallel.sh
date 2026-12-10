mkdir -p ./builds

gfortran -O3 -march=native -funroll-loops -fopenmp -fwrapv -g \
    ./include/mt19937_par.f90 ./include/cli_helper.f90 ./include/xoshiro256.f90\
    ./$1.f90 \
    -o ./builds/$1.out