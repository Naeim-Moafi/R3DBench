# CXXFLAGS =	-O2 -Wall -pipe -march=native -std=c++17


# OBJS = RNAStructure.o functions.o Nucleotide_Base3Atoms.o Point3D.o read_pdb.o superimpose.o

# TARGET =	RNAStructure.o functions.o Nucleotide_Base3Atoms.o Point3D.o read_pdb.o superimpose.o

# all: RMSDwithAllPermutations

# RMSDwithAllPermutations: $(OBJS)
# 	    $(CXX) -o RMSDwithAllPermutations $(OBJS)

# clean:
# 	rm -f $(OBJS) $(TARGET) RMSDwithAllPermutations

CXX = g++
CXXFLAGS = -O2 -Wall -pipe -march=native -std=c++17
LDFLAGS = -static -static-libstdc++ -static-libgcc

OBJS = RNAStructure.o functions.o Nucleotide_Base3Atoms.o Point3D.o \
       read_pdb.o superimpose.o

TARGET = RMSDwithAllPermutations

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CXX) $(LDFLAGS) -o $(TARGET) $(OBJS)

%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

clean:
	rm -f $(OBJS) $(TARGET)
