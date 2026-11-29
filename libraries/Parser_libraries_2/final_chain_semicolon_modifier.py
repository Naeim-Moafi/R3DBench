#!/usr/bin/env python
# -*- coding: utf-8 -*-
import argparse
from argparse import RawTextHelpFormatter
import json
from JSONParser import sep_nuclNum_chainid

def argument_parser():

    parser = argparse.ArgumentParser(description=__doc__, prog='final chain semicolon modifier.py', formatter_class=RawTextHelpFormatter)
    parser.add_argument("-i", "--inputfile", dest="json_file", required=True,
                        help="A json file from ClaRNA.")
    parser.add_argument("-s", "--structure", dest="structure_file",required=True,help="output directory.")
    parser.add_argument("-o", "--output", dest="output_file",required=False)
    parser.add_argument("-S", "--sequence", dest="sequence",required=True)

    args = parser.parse_args()
    
    inputfile = args.json_file
    input_structure = args.structure_file
    output = args.output_file
    sequence_txt_file=args.sequence
    return inputfile, input_structure, output, sequence_txt_file

def pairing_positions(s1):
    mydict={"(":"0","[":"1","<":"2","{":"3","A":"4","B":"5","C":"6","D":"7","E":"8"}
    mydict1={")":"0","]":"1",">":"2","}":"3","a":"4","b":"5","c":"6","d":"7","e":"8"}
    Final_pairs=[];stack=[];top=0;  stack1=[];
    for i in range(len(s1)):
        if s1[i] in mydict:
            stack.append([i,mydict[s1[i]]])
        if s1[i] in mydict1:
            stack1.append([i,mydict1[s1[i]]])
    lengh=(len(stack)-1)
    for i in range(lengh,-1,-1):
        for j in range(lengh+1):
            if (stack[i][-1])==(stack1[j][-1]) and (stack1[j][0]>stack[i][0]):
                #print((stack[i][0],stack1[j][0]))
                Final_pairs.append((stack[i][0],stack1[j][0]))
                del(stack[i][-1])
                del(stack1[j][-1])
    return(Final_pairs)

def Cumulative(list_):
    cu_list = []
    length = len(list_)
    cu_list = [sum(list_[0:x:1]) for x in range(0, length+1)]
    return cu_list[1:]
def space_modifier(input_file_json):
    f=open(input_file_json,'r')
    spaces=[]
    l_chain=[]
    json_tmp=json.load(f)
    nodes=json_tmp['nodes']
    for i in range(len(nodes)):
        l_chain.append(nodes[i]['id'].split('_')[0])  
    uniq_chain=sorted(list(set(l_chain)))
    my_dict = {i:l_chain.count(i) for i in uniq_chain}
    f.close()
    for i in my_dict.values():
        spaces.append(i)
    return spaces
def split(word):
    return [char for char in word]

def semi_colon_applier(list_spaces,string_):
        start=0
        string_final=""
        for end in spaces:
            string_final+=(string_[start:end])+';'
            start=end;

        return (string_final[:-1])

if __name__ == '__main__':
    
    input_json_file, input_structure_file, output,sequence_txt_file = argument_parser()
    f_sequence=open(sequence_txt_file,'r')
    output_final=open(output,'w')
    SEQUNES=f_sequence.readlines()[1].replace(" ",";")

    spaces=space_modifier(input_json_file)
    spaces=Cumulative(spaces)
    input_structure_file=open(input_structure_file,'r')
    input_structure_file_lines=input_structure_file.readlines()
    intra_list=[]
    inter_list=[]
    for line in input_structure_file_lines:
        end=0
        start=0
        intra_chain=[]
        intra_chain_positions=[]
        ends_lists=[]
        l_chain=[]
        intra_chain_structure=split((len(line)-1)*'.')
        inter_chain_structure=split((len(line)-1)*'.')
        final_txt_list=[]
        pair_pos=pairing_positions(line)
        if len(spaces)>1:
            for i in range(len(spaces)):
                if i==0:
            #             final_txt_list.append(basename + '_' + uniq_chain[i] + ":\n")
                    final_txt_list.append(line[:spaces[i]]+ "\n")
                else:
            #             final_txt_list.append(basename + '_' +  uniq_chain[i] +":\n")
                    final_txt_list.append(line[spaces[  i-1]:spaces[i]]+"\n")
            #     final_txt_list.append("\n")
        else:
            final_txt_list.append(line)
        for struct in final_txt_list:
            end= start + len(struct) - 2;
            ends_lists.append(end)
            for i,j in pair_pos:
                if i>=start and i<=end and j>=start and j<=end:
                    intra_chain_structure[i]='('
                    intra_chain_structure[j]=')'
            start = end +1 ;

        intra_pair_pos=pairing_positions(''.join(intra_chain_structure))
        if len(spaces)>1:
            for pair in pair_pos:
                if pair not in intra_pair_pos:
                    inter_chain_structure[pair[0]]='('
                    inter_chain_structure[pair[1]]=')'
        intra_list.append(semi_colon_applier(spaces,''.join(intra_chain_structure)))
        inter_list.append(semi_colon_applier(spaces,''.join(inter_chain_structure)))

    output_final.write('>sequence\n')
    output_final.write(SEQUNES[:-1]+'\n')
    output_final.write('>intra_chain_pairs\n')
    intra_backup=""
    inter_backup=""
    for intra_ in intra_list:
        if intra_backup != intra_:
            output_final.write(intra_+'\n')
        intra_backup=intra_
    output_final.write('>inter_chain_pairs\n')
    for inter_ in inter_list:
        if inter_backup != inter_:
            output_final.write(inter_+'\n')
        inter_backup=inter_

