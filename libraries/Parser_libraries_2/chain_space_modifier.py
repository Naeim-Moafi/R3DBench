#!/usr/bin/env python
# -*- coding: utf-8 -*-
import argparse
from argparse import RawTextHelpFormatter
import json
from JSONParser import sep_nuclNum_chainid

def argument_parser():

    parser = argparse.ArgumentParser(description=__doc__, prog='ClaRNA_parser.py', formatter_class=RawTextHelpFormatter)
    parser.add_argument("-i", "--inputfile", dest="json_file", required=True,
                        help="A json file from ClaRNA.")
    parser.add_argument("-s", "--structure", dest="structure",required=True,help="output directory.")
    parser.add_argument("-o", "--output", dest="output",required=True)
    args = parser.parse_args()

    
    inputfile = args.json_file
    input_structure = args.structure
    output = args.output
    return inputfile, input_structure, output

def Cumulative(lists):
    cu_list = []
    length = len(lists)
    cu_list = [sum(lists[0:x:1]) for x in range(0, length+1)]
    return cu_list[1:]
 


if __name__ == '__main__':
    
    inputfile, input_structure, output = argument_parser()
    f=open(inputfile,'r')
    json_tmp=json.load(f)
    nodes=json_tmp['nodes']
    f.close()

    l_chain=[]
    for i in range(len(nodes)):
        l_chain.append(sep_nuclNum_chainid(nodes[i]['id'])[0])  
    uniq_chain=sorted(list(set(l_chain)))
    my_dict = {i:l_chain.count(i) for i in uniq_chain}
    spaces=[]
    f2=open(input_structure,'r')
    for i in my_dict.values():
        spaces.append(i)
    lines=f2.readlines()
    spaces=Cumulative(spaces)
    # print(spaces)
    final_txt_list=[]
    for line in lines:
        if line[0] == '>':
            final_txt_list.append(line[:-1])
        if line[0] != '>':
            for i in range(len(spaces)):
                if i==0:
                    if spaces[i]==spaces[-1]:
                        final_txt_list.append(line[:spaces[i]])
                    else:
                     final_txt_list.append(line[:spaces[i]]+ " ")
                else:
                    if spaces[i] == spaces[-1]:
                        final_txt_list.append(line[spaces[i-1]:spaces[i]])
                    else:
                        final_txt_list.append(line[spaces[i-1]:spaces[i]]+" ")
        final_txt_list.append("\n")
    f2.close()
    f=open(output,'w')
    for line in final_txt_list:
        f.write(line)