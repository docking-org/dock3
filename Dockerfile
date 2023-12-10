# Use an official base image with Fortran installed
FROM ubuntu:latest

# Install Fortran compiler and other necessary tools
RUN apt-get update && apt-get install -y \
    gfortran \
    zlib1g-dev \
    make \
    && rm -rf /var/lib/apt/lists/*

# Set the working directory in the container
WORKDIR /usr/src/dock3

# Copy the DOCK program into the container
COPY . .

# Compile the DOCK program
RUN cd src/libfgz && COMPILER=gnu make clean && COMPILER=gnu make
RUN cd src/i386 && COMPILER=gnu make clean && COMPILER=gnu make && COMPILER=gnu make

# Run the program
ENV RUNDIR="."
CMD cd /data/$RUNDIR && /usr/src/dock3/src/i386/dock64 INDOCK

