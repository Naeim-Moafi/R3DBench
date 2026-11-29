// import required libraries
#include <stdio.h>
#include <stdlib.h>
#include <iostream>
#include <string.h>
#include <vector>

// global variables and MACROS
#define READONLY "r"
#define WRITEONLY "w"
#define APPEND	"a"
#define LINE_MAX 1000
#define MAXCHAR 100

using namespace std;

//functions' prototypes:
char *del_spaces(char *out_str, const char *inp_str);
void delete_before_atom(const char *inp_filename,const char* output_filename);
void read_write_file(const char *inp_filename, const char *out_filename);

int main(int argc, char* argv[]){
	char *filename1,filename2[10000],filename3[10000];
	int inp_length;
	
	if(argc < 2){
		printf("usage: DNA2RNA_pdb.exe PDB_file\n");
		exit(EXIT_FAILURE);
	}
	
	filename1 = argv[1];
	inp_length = strlen(filename1);

	strncpy(filename2,filename1,inp_length - 4);
	strncpy(filename3,filename1,inp_length - 4);
	
	filename2[inp_length - 4]='\0';
	filename3[inp_length - 4]='\0';
	strcat(filename2,"_new.pdb");
	strcat(filename3,"_RNA.pdb");
	printf("new pdb file name just with ATOM record name: %s\nRNA-like pdb file name: %s\n",filename2,filename3);
	delete_before_atom(filename1,filename2);
	read_write_file(filename2,filename3);
	
	
	return 0;
}
// functions:
void delete_before_atom(const char *input_filename,const char *output_filename){
	FILE *inpf,*outpf;
	char line[1024],temp_buffer[10];
	register int i;
	
	if((inpf = fopen(input_filename,READONLY))== NULL){
		fprintf(stderr,"ERROR in opening %s file (in file %s, function %s, line %d)\n",input_filename,__FILE__,__FUNCTION__,__LINE__);
		exit(EXIT_FAILURE);
	}
	if((outpf =fopen(output_filename,WRITEONLY))== NULL){
		printf("ERROR in opening %s file(in file %s line %d)\n",output_filename,__FILE__,__LINE__);
		exit(EXIT_FAILURE);
	}
		
	while(fgets(line,LINE_MAX,inpf) != NULL){
		for(i = 0; i < 6; i++){
			temp_buffer[i] = line[i];
		}
		temp_buffer[i] = '\0';
		if((strcmp(temp_buffer,"ATOM  ")) == 0 or (strcmp(temp_buffer,"TER   ")) == 0 ){
			fprintf(outpf,"%s",line);
		}
		if((strcmp(temp_buffer,"ENDMDL")) == 0){
			break;
		}
		if((strcmp(temp_buffer,"END   ")) == 0){
			break;
		}
	}
	fclose(inpf);
	fclose(outpf);
	
}

void read_write_file(const char *inp_filename, const char *out_filename){
	FILE *inpf, *outpf;
	char line[MAXCHAR],record_name[MAXCHAR],atom_name[MAXCHAR],nucleotide_name[MAXCHAR],chain_id[MAXCHAR],s12[MAXCHAR];
	char nucle_name[MAXCHAR];
	double x,y,z,bfactor,occupancy;
	int	atom_number,nucleotide_number;
	int number_atoms = 0;
	
	if((inpf = fopen(inp_filename,READONLY)) == NULL){
		printf("ERROR in opening file %s(in file %s,function %s, line %d)",inp_filename,__FILE__,__FUNCTION__,__LINE__);
	}
	
	if((outpf = fopen(out_filename,WRITEONLY))== NULL){
		printf("ERROR in opening file %s (in file %s, funciton %s, line %d)",out_filename,__FILE__,__FUNCTION__,__LINE__);
	}
		
	while(fgets(line,LINE_MAX,inpf) != NULL){
		sscanf(line,"%s %d %s %s %s %d %lf %lf %lf %lf %lf %s",record_name,&atom_number,atom_name,nucle_name,chain_id,&nucleotide_number,&x,&y,&z,&occupancy,&bfactor,s12);
		if((strcmp(nucle_name,"DA")==0 || (strcmp(nucle_name,"A"))==0)){
			strcpy(nucleotide_name,"A");
		}
		else if((strcmp(nucle_name,"DC"))==0 || (strcmp(nucle_name,"C"))==0){
			strcpy(nucleotide_name,"C");
		}
		else if((strcmp(nucle_name,"DG"))==0 || (strcmp(nucle_name,"G"))==0){
			strcpy(nucleotide_name,"G");
		}
		else if((strcmp(nucle_name,"DT"))==0 || (strcmp(nucle_name,"T"))==0){
			strcpy(nucleotide_name,"U");
		}
		
		//cout<<Atom<<endl;
		//fprintf(stderr,"    %s",atom_name);
		//getchar();
		int atom_name_length = strlen(atom_name);
		
		if(strlen(nucle_name)>=3 or atom_name_length > 4){
			//fprintf(stderr,"%d %s\n",atom_number,nucle_name);
			continue;
		}
		
		else if((strcmp(record_name,"ATOM")) == 0){
			if(atom_name_length == 4){
				fprintf(outpf,"%s  %5d %4s %3s %s%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",record_name,atom_number,atom_name,nucleotide_name,chain_id,nucleotide_number,x,y,z,occupancy,bfactor);
			}
			else if(atom_name_length == 3){
				fprintf(outpf,"%s  %5d  %3s %3s %s%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",record_name,atom_number,atom_name,nucleotide_name,chain_id,nucleotide_number,x,y,z,occupancy,bfactor);
			}
			else if(atom_name_length == 2){
				fprintf(outpf,"%s  %5d  %2s %4s %s%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",record_name,atom_number,atom_name,nucleotide_name,chain_id,nucleotide_number,x,y,z,occupancy,bfactor);
			}
			else{
				fprintf(outpf,"%s  %5d  %s %5s %s%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",record_name,atom_number,atom_name,nucleotide_name,chain_id,nucleotide_number,x,y,z,occupancy,bfactor);
			}
		}
		else{
			fprintf(outpf,"%s\n",record_name);
		}
		//getchar();
		number_atoms++;
	}
	cout<<"number of atoms in this file: "<<number_atoms<<endl;
	//getchar();
	//for(i = 0; i < number_atoms; i++){
		////ATOM  %5d %4s %3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf
		//fprintf(stderr,"%6s%5d\n",atom_v[i].record_name);
		////fflush(outpf);
	//}
	fclose(inpf);
	fclose(outpf);
}

char *del_spaces(char *out_str, const char *inp_str)
{
    unsigned int i,j;
  
    for(i=0,j=0;i<strlen(inp_str);i++)
	if(inp_str[i]!=' ')
	    {out_str[j]=inp_str[i]; j++;}
    out_str[j]=0;

    return out_str;
}
