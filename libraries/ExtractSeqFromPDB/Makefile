CXXFLAGS =	-O2 -Wall -pipe -march=native -std=c++17


OBJS = extractSeqFromPDB.o functions.o Nucleotide_Base3Atoms.o Point3D.o read_pdb.o

TARGET =	extractSeqFromPDB.o functions.o Nucleotide_Base3Atoms.o Point3D.o read_pdb.o  

all: extractSeqFromPDB

extractSeqFromPDB: $(OBJS)
	    $(CXX) -o extractSeqFromPDB $(OBJS)

clean:
	rm -f $(OBJS) $(TARGET) extractSeqFromPDB
