CXXFLAGS =	-O2 -Wall -pipe -march=native -std=c++17

OBJS = DNA2RNA_pdb.o

TARGET =	DNA2RNA_pdb.o  

all: DNA2RNA_pdb

DNA2RNA_pdb: $(OBJS)
	    $(CXX) -o DNA2RNA_pdb $(OBJS)

clean:
	rm -f $(OBJS) $(TARGET) DNA2RNA_pdb
