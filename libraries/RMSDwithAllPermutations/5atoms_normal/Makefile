CXXFLAGS =	-O2 -Wall -pipe -march=native -std=c++17


OBJS = RNAStructure.o functions.o Nucleotide_Base3Atoms.o Point3D.o read_pdb.o superimpose.o

TARGET =	RNAStructure.o functions.o Nucleotide_Base3Atoms.o Point3D.o read_pdb.o superimpose.o

all: RMSDwithAllPermutations

RMSDwithAllPermutations: $(OBJS)
	    $(CXX) -o RMSDwithAllPermutations $(OBJS)

clean:
	rm -f $(OBJS) $(TARGET) RMSDwithAllPermutations
