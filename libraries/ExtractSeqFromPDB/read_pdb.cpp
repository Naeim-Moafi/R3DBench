#include<stdio.h>
#include<string.h>
#include<stdlib.h>

#include "read_pdb.h"
#include "Point3D.h"

#define MAX_N_ITEMS 4
#define MAX_STR_LENGTH 32

#undef _TEST_

const int MAX_LINE_LENGHT=1024;
/*
char *del_spaces(char *out_str, const char *inp_str)
{
    unsigned int i,j;
  
    for(i=0,j=0;i<strlen(inp_str);i++)
	if(inp_str[i]!=' ')
	    {out_str[j]=inp_str[i]; j++;}
    out_str[j]=0;

    return out_str;
}
*/

int are_there_spaces(const char *inp_str)
{
    unsigned int i;
  
    for(i=0;i<strlen(inp_str);i++)
	if(inp_str[i]==' ')
	    return 1;

    return 0;
}

int split_string(char **output_list, char *string2parse, const char *delim_string, int max_n_items)
{
    char *curr_token,*saveptr;
    int n_items=0;
  
    curr_token=strtok_r(string2parse,delim_string,&saveptr);
    while(curr_token!=NULL)
    {
	output_list[n_items]=curr_token;
	n_items++;
	curr_token=strtok_r(NULL,delim_string,&saveptr);
	if(n_items>=MAX_N_ITEMS)
	{
	    fprintf(stderr,"too many items in output list from parsing in function split_string(char*,const char*,char**,int)\n");
	    fprintf(stderr,"increase constant MAX_N_ITEMS and recompile\n");
	    exit(EXIT_FAILURE);
	}
    }
    return n_items;
}

void T_read_pdb::test_split_string(char *inp_string)
{
    char *splitted_string[MAX_N_ITEMS];
    int n_items, i;
    
    n_items = split_string(splitted_string,inp_string," ",MAX_N_ITEMS);
    
fprintf(stderr,"n_items = %d\n",n_items);

    for(i=0;i<n_items;i++)
	fprintf(stderr,"%d _%s_\n",i+1,splitted_string[i]);
}

//-------- moze dodac jakies zabezpieczenie zeby zapobiec wywolaniu get_atom bez wczesniejszego zaladowanie pliku pdb

int T_read_pdb::read_file(const char *filename)
{
  FILE *inpfile;
  char curr_line[MAX_LINE_LENGHT];//, curr_chain_id;
//  int curr_res_nr;
  int n_atoms_in_res,n_residues_in_chain,residues_counter,i;

  Atom curr_atom;

  v_atoms.reserve(MAX_N_ATOMS_IN_PDB); //reserve something just in case, in previous version number of atoms were limited

  if(!(inpfile=fopen(filename,"r"))) {printf("error reading file: %s\n",filename); exit(0);}

  n_atoms=0;
  while(fgets(curr_line, MAX_LINE_LENGHT, inpfile)!=NULL)
  {
    if(fill_atom_strc(&curr_atom, curr_line))
    {
      v_atoms.push_back(curr_atom);
      n_atoms++; //when C++ vector is used this is not necessary, however is heritage from previous solution, maybe to be changed in future
    }
/* ---- old version
    if(fill_atom_strc(v_atoms+n_atoms, curr_line)) n_atoms++;
    if(n_atoms>=MAX_N_ATOMS_IN_PDB)
      {
        fprintf(stderr,"too many atoms in pdb file, increase MAX_N_ATOMS_IN_PDB and recompile\n");
	exit(1);
      }
*/
  }
  fclose(inpfile);

  if(n_atoms == 0){
    fprintf(stderr, "\ninput file: %s, contains no atoms, a proper pdb file is required\n", filename);
    exit(EXIT_FAILURE);
  }
  
  v_residue_pointers.resize(n_atoms); //setting vector size, to be used as a table, new ver
  v_chain_pointers.resize(n_atoms); //setting vector size, to be used as a table, new ver

//------------------- dividing atoms into residues - filling v_residue_pointers[]
  
  n_residues=0;
  n_atoms_in_res=0;
//  curr_res_nr=v_atoms[0].nuclNumber;
  v_residue_pointers[0].start_index=0;
  for(i=0;i<n_atoms-1;i++)
  {
    n_atoms_in_res++;
    if(v_atoms[i].nuclNumber!=v_atoms[i+1].nuclNumber)
    {
      v_residue_pointers[n_residues].n_atoms=n_atoms_in_res;
      v_residue_pointers[n_residues+1].start_index=i+1;
      n_residues++;
      n_atoms_in_res=0;
    }
  }
  v_residue_pointers[n_residues].n_atoms=n_atoms_in_res+1;
  n_residues++;
  
//printf("n_atoms_in_res = %3d\n",n_atoms_in_res);

//----------- end filling -----------------------------------------------------------

//--------------- detecting chains and dividing residues into chain - filling v_chains_pointers[]

  n_chains=0;
  n_residues_in_chain=0;
  residues_counter=0;
//  curr_chain_id=v_atoms[0].chainId; //---------sprawdzic cala reszte, a nie tylko pierwszy atom reszty
  v_chain_pointers[0].start_index=0;
  v_chain_pointers[0].n_residues_sum=0;
  for(i=0;i<n_residues-1;i++)
  {
    n_residues_in_chain++;
    residues_counter++;
    if(v_atoms[v_residue_pointers[i].start_index].chainId!=v_atoms[v_residue_pointers[i+1].start_index].chainId)
    {
      v_chain_pointers[n_chains].n_residues=n_residues_in_chain;
      v_chain_pointers[n_chains+1].n_residues_sum=residues_counter;
      v_chain_pointers[n_chains+1].start_index=v_residue_pointers[i+1].start_index;
      n_chains++;
      n_residues_in_chain=0;
    }
  }
  v_chain_pointers[n_chains].n_residues=n_residues_in_chain+1;
  n_chains++;
  
//printf("n_chains = %d\n",n_chains);

//---------- end detecting chains----------------------------------------------------

  selected_chain=0;
  
  return n_atoms;
}

int T_read_pdb::fill_atom_strc(Atom *i_atom, char *inp_bufor)
{
  char temp_bufor[1024];
  int i, inp_length;

  inp_length = strlen(inp_bufor)+1;

  for(i=0;i<6;i++) if(inp_bufor[i]) temp_bufor[i]=inp_bufor[i]; else return 0;
  temp_bufor[i]=0;
  if(strcmp(temp_bufor,"ATOM  ") && strcmp(temp_bufor,"HETATM")) return 0;
#ifdef _TEST_
printf("%s ",temp_bufor); 
#endif

  for(i=0;i<5;i++) if(i+6<inp_length && inp_bufor[i+6]) temp_bufor[i]=inp_bufor[i+6]; else return 0;
  temp_bufor[i]=0;
  i_atom->atomNumber=atoi(temp_bufor);
#ifdef _TEST_
printf("%s ",temp_bufor);
#endif

  for(i=0;i<4;i++) if(i+12<inp_length && inp_bufor[i+12]) temp_bufor[i]=inp_bufor[i+12]; else return 0;
  temp_bufor[i]=0;
  strcpy(i_atom->atomName,temp_bufor);
#ifdef _TEST_
printf("%s ",temp_bufor);
#endif

  for(i=0;i<3;i++) if(i+17<inp_length && inp_bufor[i+17]) temp_bufor[i]=inp_bufor[i+17]; else return 0;
  temp_bufor[i]=0;
  strcpy(i_atom->nuclName,temp_bufor);
#ifdef _TEST_
printf("%s ",temp_bufor);
#endif

  if(inp_bufor[i+21]) i_atom->chainId=inp_bufor[i+18]; else return 0;  //<--- here may be an error
#ifdef _TEST_
printf("%c ",i_atom->chainId);
#endif

  for(i=0;i<4;i++) if(i+22<inp_length && inp_bufor[i+22]) temp_bufor[i]=inp_bufor[i+22]; else return 0;
  temp_bufor[i]=0;
  i_atom->nuclNumber=atoi(temp_bufor);
#ifdef _TEST_
printf("%s ",temp_bufor);
#endif

  if(30+8 < inp_length){
    strncpy(temp_bufor,inp_bufor+30,8);
    temp_bufor[8]=0;
    i_atom->coord.x=atof(temp_bufor); //<---- maybe it would be worth correcting and control conversion
  }
  else
    return 0;

#ifdef _TEST_
printf("%s ",temp_bufor);
#endif

  if(38+8 < inp_length){
    strncpy(temp_bufor,inp_bufor+38,8);
    temp_bufor[8]=0;
    i_atom->coord.y=atof(temp_bufor); //<---- maybe it would be worth correcting and control conversion
  }
  else
    return 0;

#ifdef _TEST_
printf("%s ",temp_bufor);
#endif

  if(46+8 < inp_length){
    strncpy(temp_bufor,inp_bufor+46,8);
    temp_bufor[8]=0;
    i_atom->coord.z=atof(temp_bufor); //<---- maybe it would be worth correcting and control conversion
  }
  else
    return 0;

#ifdef _TEST_
printf("%s\n",temp_bufor);
#endif

  if(54+6 < inp_length){
    strncpy(temp_bufor,inp_bufor+54,6);
    temp_bufor[6]=0;
    i_atom->occupancy=atof(temp_bufor);
  }
  else
    i_atom->occupancy=1.0;
  
#ifdef _TEST_
printf("%s\n",temp_bufor);
#endif

  if(60+6 < inp_length){
    strncpy(temp_bufor,inp_bufor+60,6);
    temp_bufor[6]=0;
    i_atom->bfactor=atof(temp_bufor);
  }
  else
    i_atom->bfactor=0.0;
    
#ifdef _TEST_
printf("%s\n",temp_bufor);
#endif
  
  return 1;
}

void T_read_pdb::display_line(int i_line)
{
  if(i_line<n_atoms && i_line>=0)
  {
    printf("_%3d_ _%3d_ _%5s_ _%4s_ _%c_ _%6.3lf_ _%6.3lf_ _%6.3lf_\n", v_atoms[i_line].nuclNumber,v_atoms[i_line].atomNumber,
    v_atoms[i_line].nuclName, v_atoms[i_line].atomName,v_atoms[i_line].chainId,v_atoms[i_line].coord.x,v_atoms[i_line].coord.y,v_atoms[i_line].coord.z);
  }
  else
  {
    fprintf(stderr,"T_read_pdb::display_line(int): request displaying line from outside the table,\
                    function argument %d out of the table size 0-%d\n",i_line,n_atoms-1);
    exit(1);
  }
}

void T_read_pdb::display_residue_lines(int i_res)
{
  int start_index,i;
  
  if(i_res<n_residues)
  {
    start_index=v_residue_pointers[i_res].start_index;
    for(i=start_index;i<start_index+v_residue_pointers[i_res].n_atoms;i++)
      display_line(i);
  }
}

int T_read_pdb::select_chain_for_reading(int i_chain)
{
  if(i_chain>=n_chains || i_chain<0)
  {
    fprintf(stderr,"T_read_pdb::select_chain_for_reading(int): reference to the chain %d which is\
                    outside the table size 0-%d\n",i_chain,n_chains-1);
    exit(1);
  }
  
  selected_chain=i_chain;
  
  return selected_chain;
}

int T_read_pdb::get_atom(Atom *i_atom, int i_res, const char *i_name)
{
    int n_atoms_found, i, j, start_index, n_atoms_in_res, n_splitted_elems;
    char tmp_str_name[5], tmp_str_to_split[MAX_STR_LENGTH], *str_splitted[MAX_N_ITEMS];
  
    if(i_res>=n_residues || i_res<0)
    {
	fprintf(stderr,"T_read_pdb::get_atom(Tatom,int,const char): request getting residue %d which is out of the residue\
 table size 0-%d\n",i_res,n_residues-1);
	exit(EXIT_FAILURE);
    }
  
    start_index=v_residue_pointers[i_res].start_index;
    n_atoms_in_res=v_residue_pointers[i_res].n_atoms;
    n_atoms_found=0;
  
    for(i=start_index;i<start_index+n_atoms_in_res;i++)
    {
	if(are_there_spaces(i_name))      //<--- if there are spaces at the end or begining in input string (query), both strings are copied and compared
	{                                 //<--- as they are, with spaces. When there are no spaces in query, all spaces from pdb
    	                                  //<--- filed are deleted. (in data structure entire record with spaces are stored, as it is in pdb)
	    strcpy(tmp_str_name,v_atoms[i].atomName);
	    strncpy(tmp_str_to_split,i_name,MAX_STR_LENGTH-1);
	    tmp_str_to_split[MAX_STR_LENGTH-1] = 0;
	    str_splitted[0] = tmp_str_to_split;
	    n_splitted_elems = 1;
	}
	else
	{
	    del_spaces(tmp_str_name,v_atoms[i].atomName);
	    strncpy(tmp_str_to_split,i_name,MAX_STR_LENGTH-1);
	    tmp_str_to_split[MAX_STR_LENGTH-1] = 0;
	    n_splitted_elems = split_string(str_splitted,tmp_str_to_split,"|",MAX_N_ITEMS);
	}
	
	for(j=0;j<n_splitted_elems;j++)
	    if(strcmp(str_splitted[j],tmp_str_name)==0)
	    {

		if(n_atoms_found==0)
		{
		    i_atom->atomNumber=v_atoms[i].atomNumber;
		    i_atom->nuclNumber=v_atoms[i].nuclNumber;
		    strcpy(i_atom->atomName, v_atoms[i].atomName);
		    strcpy(i_atom->nuclName,v_atoms[i].nuclName);
		    i_atom->chainId=v_atoms[i].chainId;
		    
		    i_atom->coord.x=v_atoms[i].coord.x;
		    i_atom->coord.y=v_atoms[i].coord.y;
		    i_atom->coord.z=v_atoms[i].coord.z;
		    
		    i_atom->coordBackup.x=v_atoms[i].coord.x;
		    i_atom->coordBackup.y=v_atoms[i].coord.y;
		    i_atom->coordBackup.z=v_atoms[i].coord.z;
		    
		    i_atom->occupancy = v_atoms[i].occupancy;
		    i_atom->bfactor = v_atoms[i].bfactor;

		    n_atoms_found++;
		}
		else n_atoms_found++;
	    }
    }
  
    if(n_atoms_found!=1)
    {
	if(n_atoms_found==0)
	{
	    if(n_atoms_in_res>0)
	    {
		i=start_index;
		fprintf(stderr,"missing atom (or wrong file format) _%s_ in residue %d chain %c\n",i_name,v_atoms[i].nuclNumber,v_atoms[i].chainId);
	    }
	    else
		fprintf(stderr,"missing atom (or wrong file format) _%s_n",i_name);
	    strcpy(i_atom->atomName,"");
	}
	else
	{
	    i=start_index;
//      fprintf(stderr,"missing atom (or wrong file format) _%s_ in residue %d chain %c\n",i_name,v_atoms[i].nuclNumber,v_atoms[i].chainId);
	    fprintf(stderr,"more than 1 atom (%d atoms found) _%s_ in residue %d chain %c\n",n_atoms_found,i_name,v_atoms[i].nuclNumber,v_atoms[i].chainId);
	}
    }
      
//ewentualnie rozszerzyc informacje o bledzie o typ reszty, numer lancucha itp.
  
    return n_atoms_found;
}

int T_read_pdb::get_atom(Atom *i_atom, int i_res, const char *i_name, int i_chain)
{
    if(i_chain>=n_chains || i_chain<0)
    {
	fprintf(stderr,"T_read_pdb::get_atom(Tatom*,int,const char*,int): reference to the chain %d which is\
 out of the table size 0-%d\n",i_chain,n_chains-1);
	exit(EXIT_FAILURE);
    }
    if(i_res>=v_chain_pointers[i_chain].n_residues || i_res<0)
    {
	fprintf(stderr,"T_read_pdb::get_atom(Tatom*,int,const char*,int): request getting residue nr %d of chain %d which is\
 out of the table size 0-%d for this chain\n",i_res,i_chain,v_chain_pointers[i_chain].n_residues-1);
	exit(EXIT_FAILURE);
    }
  
    return get_atom(i_atom,v_chain_pointers[i_chain].n_residues_sum+i_res,i_name);
}

int T_read_pdb::get_atom_from_selected_chain(Atom *i_atom, int i_res, const char *i_name)
{
    if(i_res>=v_chain_pointers[selected_chain].n_residues || i_res<0)
    {
	fprintf(stderr,"T_read_pdb::get_atom_from_selected_chain(Tatom*,int,const char*): request getting residue nr %d of chain %d which is\
 outside the table size 0-%d for this chain\n",i_res,selected_chain,v_chain_pointers[selected_chain].n_residues-1);
	exit(EXIT_FAILURE);
    }
  
    return get_atom(i_atom,v_chain_pointers[selected_chain].n_residues_sum+i_res,i_name);
}

int T_read_pdb::get_n_residues_in_chain(int i_chain)
{
    if(i_chain>=n_chains || i_chain<0)
    {
	fprintf(stderr,"T_read_pdb::get_n_residues_in_chain(int): request getting number of residues of chain %d which is\
 out of the table size 0-%d\n",i_chain,n_chains-1);
	exit(EXIT_FAILURE);
    }
    return v_chain_pointers[i_chain].n_residues;
}

char T_read_pdb::get_chain_id(int i_chain)
{
    int start_res, start_atom;

    if(i_chain>=n_chains || i_chain<0)
    {
	fprintf(stderr,"char T_read_pdb::get_chain_id(int): request getting number of residues of chain %d which is\
 out of the table size 0-%d\n",i_chain,n_chains-1);
	exit(EXIT_FAILURE);
    }
    start_res = v_chain_pointers[i_chain].n_residues_sum;
    start_atom = v_residue_pointers[start_res].start_index;
    return v_atoms[start_atom].chainId;
}
