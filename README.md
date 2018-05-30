# README #

Library for parallel intersection detection and automatic load-balancing developed at ICS (Institute of Computational Science, Università della Svizzera italiana).
Funded partly by the Swiss National Science Foundation (SNF) under the project 156178 "Geometry-Aware FEM in Computational Mechanics".

# Developer
Dr. Patrick Zulian

# Paper:
http://epubs.siam.org/doi/abs/10.1137/15M1008361

# License
Free for accademic purposes with the condition that any derived work cites the related paper http://epubs.siam.org/doi/abs/10.1137/15M1008361.
Not free for commmercical use. For commercial purposes please contact the developer (patrick.zulian@usi.ch).

# Installation

It requires mpi (openmpi or mpich) installed on your system. 

After downloading par_moonolith:

- cd par_moonolith
- mkdir build
- cd build
- cmake .. -DCMAKE_INSTALL_PREFIX=<your installation directory> -DCMAKE_BUILD_TYPE=Release
- make
- make install



For running the examples/tests (change the build type to -DCMAKE_BUILD_TYPE=Debug):

- make pm_test
- mpiexec -np <number of processes> ./pm_test 

