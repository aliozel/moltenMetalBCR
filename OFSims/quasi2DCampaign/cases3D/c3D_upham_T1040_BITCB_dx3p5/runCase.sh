#$ -S /bin/sh
#$ -cwd                 # run in current working directory
#$ -j y
#$ -N uphamT1040BITCBdx3p5             # Name of job
#$ -pe mpich 8       # all ranks on one node ($pe_slots)
#$ -P OzelGroup
#$ -l h=!(compute-0-0.local|compute-0-1.local|compute-0-2.local)   # old nodes 0-0/1/2

# Libraries
source ~/.bashrc

# Source OF13 (+ custom libs in $FOAM_USER_LIBBIN: phaseSpecificSurfaceReactions, kOmegaSSTBIT)
export MPI_ROOT=/usr/local
export MPI_ARCH_FLAGS="-DOMPI_SKIP_MPICXX"
export MPI_ARCH_INC="-isystem $MPI_ROOT/include"
export MPI_ARCH_LIBS="-L$MPI_ROOT/lib -lmpi"
source /home/ao57/OpenFOAM/OpenFOAM-13/etc/bashrc

# Case folder
caseFolder=$PWD
caseFolderName=$(echo $caseFolder | awk -F "/" '{print $(NF-1)""$NF}')

# Go to tmp folder
cd /tmp
if [ ! -d $USER ]; then
  mkdir $USER
fi
cd $USER
if [ -d $caseFolderName ]; then
  rm -rf $caseFolderName
fi
mkdir $caseFolderName
rsync -a $caseFolder/ ./$caseFolderName/

# Go to case folder
cd $caseFolderName
echo "host $(hostname), case /tmp/$USER/$caseFolderName, start $(date)"

# Run case
./Allrun

# Copy back and remove folder on node
cd ..
rsync -uavz ./$caseFolderName/ $caseFolder/
rm -rf $caseFolderName
echo "end $(date)"
