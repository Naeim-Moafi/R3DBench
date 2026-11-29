#!/usr/bin/python3
import re
import json
from itertools import groupby
import sys
import os
from SortingDictionary import *
from InteractionDataset import *


def keyfunc(s):

    return [int(''.join(g)) if k else ''.join(g) for k,g in groupby(s,str.isdigit)]

# def internal_sort(nodes):
#     new_nodes = [];
#     list_ids=[]
#     for i in range(len(nodes)):
#         list_ids.append(nodes[i]['id'])
#     list_ids=(sorted(list_ids,key=keyfunc))
#     for id_ in list_ids:
#         for j in range(len(nodes)):
#             if id_ == nodes[j]['id']:
#                 new_nodes.append(nodes[j])

#     return new_nodes;

def internal_sort(nodes):
    new_nodes = [];
    list_ids_value=[]
    list_ids=[]
    for i in range(len(nodes)):
         chain_id, nuclNum = sep_nuclNum_chainid(nodes[i]['id']);
         list_ids_value.append((ID_Dict[chain_id], int(nuclNum)));

    # list_ids_value=sorted(list_ids_value)
    # list_ids_value.sort(key=lambda i:i[0])
    list_ids_value.sort()
    for i in list_ids_value:
        list_ids.append((ID_Dict_reverse[i[0]],i[1]));
    for id_ in list_ids:
        for j in range(len(nodes)):
            if (str(id_[0]) + '_' + str(id_[1])) == nodes[j]['id']:
                new_nodes.append(nodes[j])
            elif((str(id_[0]) + str(id_[1])) == nodes[j]['id']):
                new_nodes.append(nodes[j])

    return new_nodes;

def sort_dic(d):
    return d.get("id");

def is_desc_same(source,target,list_):
    # print("desc_direct: ", source,target, ((source,target) in list_), ((target,source) in list_))
    return (((source,target) in list_) or ((target,source) in list_))

def is_direct_same(list_, index_s, index_t):
    return ((list_[index_s][0], list_[index_s][1]) == (list_[index_t][0], list_[index_t][1]));

def is_reciprocal_same(list_, index_s, index_t):
    if(n > 0):    
        return ((list_[index_s][0], list_[index_s][1]) == (list_[index_t][1], list_[index_t][0]));

def is_canonical(tuple_):
 
    if((tuple_[3], tuple_[4]) in CANS):
        return True;

    else:
        return False;

def is_stacking(tuple_):
    if(tuple_[3] in STACKINGS):
        return True;
    else:
        return False;

def is_nonCanonical(tuple_):
    if(not is_canonical(tuple_)):
        if(tuple_[3] in NONCANS):
            return True;
        else:
            return False;
    else:
        return False;

def is_BaseRibose(tuple_):
    if(tuple_[3] in BR_LIST):
        return True;
    else:
        return False;

def is_BasePhosphate(tuple_):
    if(tuple_[3] in BP_LIST):
        return True;
    else:
        return False;
def sep_nuclNum_chainid(str_):
    if '_' in list(str_):
        chain_id,nucl_number=str_.split('_')[0],str_.split('_')[1]

    else:
        nucl_number=''.join(re.findall(r'\d',str_))
        chain_id=''.join(re.findall(r'.?[A-Za-z]',str_))
    
    return(chain_id,nucl_number)

def create_secondary_structure(source, target,sequence_lenght, dot_dash = '.'):
    if(source > target):
        temp = source;
        source = target;
        target = temp;
    raw_string = dot_dash*sequence_lenght
    raw_string=list(raw_string)
    raw_string[source]="("
    raw_string[target]=")"
    return (''.join(raw_string))

def gen_consensus_input(structure_list, sequence_lenght, consensus_output_name):
    with open(consensus_output_name,'w') as f:
        if len(structure_list) ==0:
            f.write('.' * sequence_lenght)
        else:
            for elem_ in structure_list:
                f.write(create_secondary_structure(elem_[0], elem_[1], sequence_lenght,  '-') + '\n')

def run_consensus(input_file, output_file):
    size=os.path.getsize(input_file)
    path = os.getcwd() + '/libraries/Parser_libraries_2'
    consPath = path + '/SS_consensus/find_SS_consensus '

    if size > 0:
        with open(input_file,'r'):
            cmd= consPath + input_file + " .5 | grep -A 1 '>consensus_pairs_unique_single_line' | tail -1 >" +output_file 
            os.system(cmd)
            cmd= path + "/clarna_struct_compressor.py -i " + input_file + " -c " + output_file + " -o " + output_file + " && sed -i 's/-/./g' " + output_file
            os.system(cmd)
         

def is_swap_possible(tuple_):
    if(is_canonical(tuple_) or is_nonCanonical(tuple_) or is_stacking(tuple_)):
        return True;
    return False;

def is_duplication(tuple_,list_):
    new_list_=[]
    new_tuple_=(tuple_[0],tuple_[1],tuple_[3],tuple_[4])
    for i in range(len(list_)):
        new_list_.append((list_[i][0],list_[i][1],list_[i][3],list_[i][4]))
    if(new_tuple_ in new_list_):
        return True;
    return False;

def list2csv(list_,filename):
    with open(filename,'w') as f:
        for elem_ in list_:
            f.write(str(elem_[0])+','+ str(elem_[1])+','+str(elem_[3])+','+ str(elem_[4])+','+str(elem_[2])+'\n')

def csv2list(filename):
    list_=[]
    with open(filename, 'r') as f:
        for line in f:
            lst=line.split(',')
            if len(lst)==5:
                elem=(int(lst[0]),int(lst[1]),float(lst[4]),lst[2],lst[3])
                list_.append(elem)

    return sorted(list_)

def weight_priority(inputFile, outputFile):
    cwd = os.getcwd();
    cmd =  cwd +'/libraries/Parser_libraries_2/jq_parser.sh ' + inputFile + ' ' + outputFile;
    os.system(cmd);

def remove_extra_files(outputPath):
    cmd = "rm -f " + outputPath+ "*.tout && rm -f " + outputPath+ "*.tinp";
    os.system(cmd);

class JSONPareser:
    def __init__(self, input_file_path, output_file_path, threshold=.5):
        self.output_file_path = output_file_path
        self.threshold = threshold;
        self.list_all = [];
        self.list_above_threshold = [];
        self.list_below_threshold = [];
        self.second_list_above_threshold = [];
        self.second_list_below_threshold = [];
        self.final_list_below_threshold = [];
        self.final_list_above_threshold = [];
        self.cans_above=[]
        self.noncans_above=[]
        self.stacking_above=[]
        self.br_above=[]
        self.bp_above=[]
        self.others_above=[]
        self.cans_below=[]
        self.noncans_below=[]
        self.stacking_below=[]
        self.br_below=[]
        self.bp_below=[]
        self.others_below=[]
        self.basename=(os.path.basename(input_file_path)).split('.')[0]
        

        if not (self.output_file_path):
            raise Exception('there is no out file')

        f = open(input_file_path)
        data=json.load(f)

        self.links = data['links']
        self.nodes = data['nodes']
        self.sequence_lenght=len(self.nodes)
        self.num_possible_interactions = len(self.links);
        self.sequence = "";
    
    def index_location(self, string_):
        for i in range(self.sequence_lenght):
            if self.nodes[i]['id']==string_:
                return i

    def create_sequence(self):
        for i in range(self.sequence_lenght):
            self.sequence+=self.nodes[i]['resname']

    def id2string(self):
        for i in range(self.num_possible_interactions):
            source_index = self.links[i]["source"]
            target_index = self.links[i]["target"]
            print(source_index, target_index)
            input()

            self.links[i]["source"] = self.nodes[source_index]["id"]
            self.links[i]["target"] = self.nodes[target_index]["id"]

    def string2id(self):
        for i in range(self.num_possible_interactions):
            self.links[i]['target'] = self.index_location(self.links[i]['target']);
            self.links[i]['source'] = self.index_location(self.links[i]['source']);
    

    # def unified_inputs(self):
        # if(self.links[0]['source'] != self.nodes[0]['id']):
        #     self.id2string();
        # # self.nodes.sort(key=sort_dic);
        # self.nodes = internal_sort(self.nodes);
        # self.string2id();
    def unified_inputs(self):
    # If source/target are integer indexes, convert them to node id strings.
    # If they are already strings like "B_23", skip this step.
        if self.links and isinstance(self.links[0]["source"], int):
            self.id2string()

        self.nodes = internal_sort(self.nodes)
        self.string2id()





    def sep_links_by_threshold(self):
        for i in range(self.num_possible_interactions):
            id_s, num_s = sep_nuclNum_chainid(self.nodes[self.links[i]['source']]['id'])
            id_t, num_t = sep_nuclNum_chainid(self.nodes[self.links[i]['target']]['id'])
            if self.links[i]['weight'] > self.threshold:
                (source,target,weight,type_,n_type)= (self.links[i]['source'],
                                                    self.links[i]['target'],
                                                    self.links[i]['weight'],
                                                    self.links[i]['desc'],
                                                    self.links[i]['n_type'])
                self.list_all.append((source,target,weight,type_,n_type))

                if(is_swap_possible((source,target,weight,type_.replace("?",""),n_type))):
                    if (id_s < id_t):
                        self.fill_interactions_lists_above((source,target,weight,type_.replace("?",""),n_type))
                    elif(id_s == id_t):
                        if(int(num_s) < int(num_t)):
                            self.fill_interactions_lists_above((source,target,weight,type_.replace("?",""),n_type))
                        else:
                            self.fill_interactions_lists_above((target,source,weight,INTERACTIONS_DICT[type_.replace("?","")],n_type[1]+n_type[0]))
                    else:
                        self.fill_interactions_lists_above((target,source,weight,INTERACTIONS_DICT[type_.replace("?","")],n_type[1]+n_type[0]))
                else:
                    self.fill_interactions_lists_above((source,target,weight,type_.replace("?",""),n_type))
            else:
                if self.links[i]['weight'] > 0:
                    (source,target,weight,type_,n_type)= (self.links[i]['source'],
                                                        self.links[i]['target'],
                                                        self.links[i]['weight'],
                                                        self.links[i]['desc'],
                                                        self.links[i]['n_type'])

                    if(is_swap_possible((source,target,weight,type_.replace("?",""),n_type))):
                        if (id_s < id_t):
                            self.fill_interactions_lists_below((source,target,weight,type_.replace("?",""),n_type))
                        elif(id_s == id_t):
                            if(int(num_s) < int(num_t)):
                                self.fill_interactions_lists_below((source,target,weight,type_.replace("?",""),n_type))
                            else:
                                self.fill_interactions_lists_below((target,source,weight,INTERACTIONS_DICT[type_.replace("?","")],n_type[1]+n_type[0]))
                        else:
                            self.fill_interactions_lists_below((target,source,weight,INTERACTIONS_DICT[type_.replace("?","")],n_type[1]+n_type[0]))
                    else:
                        self.fill_interactions_lists_below((source,target,weight,type_.replace("?",""),n_type))
        list2csv(self.cans_above,self.output_file_path+'cans_above.tinp');
        list2csv(self.noncans_above,self.output_file_path+'noncans_above.tinp');
        list2csv(self.stacking_above,self.output_file_path+'stacking_above.tinp');                   
        list2csv(self.bp_above,self.output_file_path+'bp_above.tinp');                   
        list2csv(self.br_above,self.output_file_path+'br_above.tinp');                   
        list2csv(self.cans_below, self.output_file_path+'cans_below.tinp');
        list2csv(self.noncans_below, self.output_file_path+'noncans_below.tinp');
        list2csv(self.stacking_below, self.output_file_path+'stacking_below.tinp');
        list2csv(self.bp_below,self.output_file_path+'bp_below.tinp');                   
        list2csv(self.br_below,self.output_file_path+'br_below.tinp');   



    def final_check_by_weight(self):
        weight_priority(self.output_file_path+'cans_above.tinp',self.output_file_path+'cans_above.tout')
        
        self.cans_above=csv2list(self.output_file_path+'cans_above.tout')
        

        weight_priority(self.output_file_path+'noncans_above.tinp',self.output_file_path+'noncans_above.tout')
        self.noncans_above=csv2list(self.output_file_path+'noncans_above.tout')

        weight_priority(self.output_file_path+'stacking_above.tinp',self.output_file_path+'stacking_above.tout')
        self.stacking_above=csv2list(self.output_file_path+'stacking_above.tout')

        weight_priority(self.output_file_path+'br_above.tinp',self.output_file_path+'br_above.tout')
        self.br_above=csv2list(self.output_file_path+'br_above.tout')

        weight_priority(self.output_file_path+'bp_above.tinp',self.output_file_path+'bp_above.tout')
        self.bp_above=csv2list(self.output_file_path+'bp_above.tout')

        weight_priority(self.output_file_path+'cans_below.tinp',self.output_file_path+'cans_below.tout')
        self.cans_below=csv2list(self.output_file_path+'cans_below.tout')

        weight_priority(self.output_file_path+'noncans_below.tinp',self.output_file_path+'noncans_below.tout')
        self.noncans_below=csv2list(self.output_file_path+'noncans_below.tout')


        weight_priority(self.output_file_path+'stacking_below.tinp',self.output_file_path+'stacking_below.tout')
        self.stacking_below=csv2list(self.output_file_path+'stacking_below.tout')

        weight_priority(self.output_file_path+'br_below.tinp',self.output_file_path+'br_below.tout')
        self.br_below=csv2list(self.output_file_path+'br_below.tout')

        weight_priority(self.output_file_path+'bp_below.tinp',self.output_file_path+'bp_below.tout')
        self.bp_below=csv2list(self.output_file_path+'bp_below.tout')


        
    def fill_interactions_lists_above(self,tuple_):
        if (is_canonical(tuple_)):
            self.cans_above.append(tuple_)
        elif (is_nonCanonical(tuple_)):
            self.noncans_above.append(tuple_)
        elif (is_stacking(tuple_)):
            self.stacking_above.append(tuple_)
        elif (is_BaseRibose(tuple_)):
            self.br_above.append(tuple_)
        elif (is_BasePhosphate(tuple_)):
            self.bp_above.append(tuple_)
        else:
            self.others_above.append(tuple_)

    def fill_interactions_lists_below(self,tuple_):
        if (is_canonical(tuple_)):
            self.cans_below.append(tuple_)
        elif (is_nonCanonical(tuple_)):
            self.noncans_below.append(tuple_)
        elif (is_stacking(tuple_)):
            self.stacking_below.append(tuple_)
        elif (is_BaseRibose(tuple_)):
            self.br_below.append(tuple_)
        elif (is_BasePhosphate(tuple_)):
            self.bp_below.append(tuple_)
        else:
            self.others_below.append(tuple_)  

    def write_all(self):

        with open(self.output_file_path + self.basename+'.all', 'w') as output_all:
            output_all.write("ref_id,target_id,weight,type,nucleotides\n")

            for line in self.list_all:
                output_all.write(self.nodes[(line[0])]['id']+","+self.nodes[(line[1])]['id']+","+str(line[2])+","+str(line[3])+","+str(line[4])+"\n")


    def write_out(self):
        
        line = ""
        with open(self.output_file_path + self.basename+'_contact_type.out', 'w') as output_file:
            
            for list_ in [self.cans_above, self.noncans_above ,self.stacking_above]: #,
                #          self.bp_above, self.br_above ]:
                for tuple_ in list_:
                    chainID_source, nuclNum_source = sep_nuclNum_chainid(self.nodes[tuple_[0]]['id']);
                    chainID_target, nuclNum_target = sep_nuclNum_chainid(self.nodes[tuple_[1]]['id']);
                    line = chainID_source.rjust(2)+ nuclNum_source.rjust(6)+ tuple_[4][0].rjust(2)+\
                           chainID_target.rjust(4)+ nuclNum_target.rjust(6)+ tuple_[4][1].rjust(2)+ ' '+\
                           tuple_[3].rjust(10) +  str(tuple_[2])[:6].rjust(10) + '\n';
                    output_file.write(line);
            
    def write_txt(self):
        with open(self.output_file_path + self.basename+'_secstr.txt', 'w') as output_file:
            output_file.write('>sequence\n');
            output_file.write(self.sequence + '\n');

            output_file.write('>canonical\n')
            if len(self.cans_above) == 0:
                output_file.write("."*self.sequence_lenght + '\n');

            for tuple_ in self.cans_above:
                output_file.write(create_secondary_structure(tuple_[0], tuple_[1],self.sequence_lenght,'.') + '\n');
            

            output_file.write('>noncanonical\n')

            if len(self.noncans_above) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            for tuple_ in self.noncans_above:
                output_file.write(create_secondary_structure(tuple_[0], tuple_[1],self.sequence_lenght,'.') + '\n');
            

            output_file.write('>stacking\n')
            if len(self.stacking_above) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            for tuple_ in self.stacking_above:
                output_file.write(create_secondary_structure(tuple_[0], tuple_[1],self.sequence_lenght,'.') + '\n');
            
            output_file.write('>base-phosphate\n')
            if len(self.bp_above) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            for tuple_ in self.bp_above:
                output_file.write(create_secondary_structure(tuple_[0], tuple_[1],self.sequence_lenght,'.') + '\n');
            

            output_file.write('>base-ribose\n')
            if len(self.br_above) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            for tuple_ in self.br_above:
                output_file.write(create_secondary_structure(tuple_[0], tuple_[1],self.sequence_lenght,'.') + '\n');

            # output_file.write('>others\n')
            # if len(self.others_above) == 0:
            #     output_file.write("."*self.sequence_lenght + '\n');
            # for tuple_ in self.others_above:
            #     output_file.write(create_secondary_structure(tuple_[0], tuple_[1],self.sequence_lenght,'.') + '\n');

            output_file.write('>canonical-below-thrshold\n')
            if len(self.cans_below) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            for tuple_ in self.cans_below:
                output_file.write(create_secondary_structure(tuple_[0], tuple_[1],self.sequence_lenght,'.') + '\n');
            

            output_file.write('>noncanonical-below-thrshold\n')
            if len(self.noncans_below) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            for tuple_ in self.noncans_below:
                output_file.write(create_secondary_structure(tuple_[0], tuple_[1],self.sequence_lenght,'.') + '\n');
            

            output_file.write('>stacking-below-thrshold\n')
            if len(self.stacking_below) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            for tuple_ in self.stacking_below:
                output_file.write(create_secondary_structure(tuple_[0], tuple_[1],self.sequence_lenght,'.') + '\n');
            
            output_file.write('>base-phosphate-below-thrshold\n')
            if len(self.bp_below) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            for tuple_ in self.bp_below:
                output_file.write(create_secondary_structure(tuple_[0], tuple_[1],self.sequence_lenght,'.') + '\n');
            

            output_file.write('>base-ribose-below-thrshold\n')
            if len(self.br_below) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            for tuple_ in self.br_below:
                output_file.write(create_secondary_structure(tuple_[0], tuple_[1],self.sequence_lenght,'.') + '\n');

            output_file.write('>others-below-thrshold\n')
            if len(self.others_below) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            for tuple_ in self.others_below:
                output_file.write(create_secondary_structure(tuple_[0], tuple_[1],self.sequence_lenght,'.') + '\n');
            
            
    def write_tsv(self):
        with open(self.output_file_path + self.basename+'_contact_type.tsv', 'w') as output_file:
            output_file.write('>sequence\n');
            output_file.write(self.sequence + '\n');
            def log_generator(interaction):
                line = ""
                for tuple_ in interaction:
                    chainID_source, nuclNum_source = sep_nuclNum_chainid(self.nodes[tuple_[0]]['id']);
                    chainID_target, nuclNum_target = sep_nuclNum_chainid(self.nodes[tuple_[1]]['id']);
                    line = tuple_[3] + '\t' + str(tuple_[2])[:5] + '\t' +\
                                  chainID_source + ',' + nuclNum_source + ',' + tuple_[4][0] + '\t' +\
                                  chainID_target + ',' + nuclNum_target + ',' + tuple_[4][1] + '\n'
                    # print(line);
                    output_file.write(create_secondary_structure(tuple_[0], tuple_[1],self.sequence_lenght,'.')+ '\t' + line);
            
            output_file.write('>canonical\n')
            if len(self.cans_above) == 0:
                output_file.write("."*self.sequence_lenght + '\n');

            log_generator(self.cans_above);
             # input();
        
            output_file.write('>noncanonical\n')
            if len(self.noncans_above) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            log_generator(self.noncans_above)

            output_file.write('>stacking\n')
            if len(self.stacking_above) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            log_generator(self.stacking_above)

            output_file.write('>base-phosphate\n')
            if len(self.bp_above) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            log_generator(self.bp_above)

            output_file.write('>base-ribose\n')
            if len(self.br_above) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            log_generator(self.br_above)

            # output_file.write('>others\n')
            # if len(self.others_above) == 0:
            #     output_file.write("."*self.sequence_lenght + '\n');
            # log_generator(self.others_above)

            output_file.write('>canonical-below-thrshold\n')
            if len(self.cans_below) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            log_generator(self.cans_below)
        
            output_file.write('>noncanonical-below-thrshold\n')
            if len(self.noncans_below) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            log_generator(self.noncans_below)

            output_file.write('>stacking-below-thrshold\n')
            if len(self.stacking_below) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            log_generator(self.stacking_below)

            output_file.write('>base-phosphate-below-thrshold\n')
            if len(self.bp_below) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            log_generator(self.bp_below)

            output_file.write('>base-ribose-below-thrshold\n')
            if len(self.br_below) == 0:
                output_file.write("."*self.sequence_lenght + '\n');
            log_generator(self.br_below)

            # output_file.write('>others-below-thrshold\n')
            # if len(self.others_below) == 0:
            #     output_file.write("."*self.sequence_lenght + '\n');
            # log_generator(self.others_below)

def chain_space_modifier(input_,output_):
    path = os.getcwd() + '/libraries/Parser_libraries_2';
    cmd= path + "/chain_space_modifier.py -i "+ input_ \
    + " -s " + output_ + " -o " + output_
    os.system(cmd);

def chain_semicolon_modifier(input_,structure_,output_,sequence_):
    path = os.getcwd() + '/libraries/Parser_libraries_2'
    cmd= path + "/final_chain_semicolon_modifier.py -i " +  input_ + " -s " + structure_ +\
    " -o " +output_ + " -S "+sequence_

    os.system(cmd);


def parising_json_pipline(inptuPath, outputPath, threshold):
    jp = JSONPareser(inptuPath, outputPath, threshold);
    jp.unified_inputs()
    jp.create_sequence();
    jp.sep_links_by_threshold();

    jp.final_check_by_weight();
    jp.write_tsv()
    jp.write_out()
    jp.write_txt()
    jp.write_all()
    # running the consensus software for canoniacal and noncanonical interactions
    gen_consensus_input(jp.cans_above, jp.sequence_lenght, outputPath + jp.basename + "_can.SS");
    run_consensus(outputPath + jp.basename+"_can.SS",outputPath + jp.basename + '_cs_can.SS');
    gen_consensus_input(jp.noncans_above, jp.sequence_lenght, outputPath + jp.basename + "_noncan.SS");
    run_consensus(outputPath + jp.basename+"_noncan.SS", outputPath + jp.basename + '_cs_noncan.SS');
    chain_space_modifier(inptuPath,outputPath + "/" + jp.basename + '_secstr.txt');
    remove_extra_files(outputPath);
    chain_semicolon_modifier(inptuPath,outputPath + jp.basename + '_cs_can.SS', outputPath + jp.basename + '_cs_can.fas',outputPath + "/" + jp.basename + '_secstr.txt')
    chain_semicolon_modifier(inptuPath,outputPath + jp.basename + '_cs_noncan.SS', outputPath + jp.basename + '_cs_noncan.fas',outputPath + "/" + jp.basename + '_secstr.txt')


if __name__ == '__main__':
    filename = sys.argv[1]
    outputPath = sys.argv[2]
    threshold = float(sys.argv[3]);
    parising_json_pipline(filename, outputPath, threshold);
