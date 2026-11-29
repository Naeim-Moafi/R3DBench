#!/usr/bin/env python
# coding: utf-8
import argparse
from argparse import RawTextHelpFormatter

def argument_parser():

    parser = argparse.ArgumentParser(
        description=__doc__,
        prog='gremlin2struct.py',
        formatter_class=RawTextHelpFormatter
    )
    parser.add_argument(
        "-i",
        "--input",
        dest="input_file_path",
        required=True,
        help="a path to the couple file."
    )
    parser.add_argument(
        "-c",
        "--consensus",
        dest="consensus_file_path",
        required=True,
        help="a path to the consensus file."
    )
    parser.add_argument(
        "-o",
        "--output",
        dest="output_file_path",
        required=True,
        help="path to output result file."
    )
    args = parser.parse_args()
    input_file_path = args.input_file_path
    output_file_path = args.output_file_path
    consensus_file_path=args.consensus_file_path
    return (
        input_file_path,
        output_file_path,
        consensus_file_path
     )


def pairing_positions(s1):
	mydict={"(":"0","[":"1","<":"2","{":"3","A":"4","B":"5","C":"6","D":"7","E":"8"}
	mydict1={")":"0","]":"1",">":"2","}":"3","a":"4","b":"5","c":"6","d":"7","e":"8"}
	Final_pairs=[];stack=[];top=0;	stack1=[];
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


def main():
    (input_file_path,
    output_file_path,
    consensus_file_path
    ) = argument_parser()
    f_input=open(input_file_path,'r')
    f_consensus=open(consensus_file_path,'r')
    f_output=open(output_file_path,'a')

    lines=f_input.readlines()
    final_structs_list=[]
    for line in lines:
        final_structs_list.append(line.split(',')[0])
    CONSENSUS=f_consensus.readlines()[0]
    ROW_STRUCTS=(len(CONSENSUS)-1)*'-'
    STRUCTS=[]
    structs=final_structs_list[:-1]
    structs_positions=[]

    for struct in structs:
        structs_positions.append(pairing_positions(struct))
    consensus_pairs=pairing_positions(CONSENSUS)
    MAIN_STRUCT=list(ROW_STRUCTS)
    List_compress=[]
    min = -1
    max = 1000000
    temp_struct=list(ROW_STRUCTS)
    TEST_STRUCT=""

    for pair in structs_positions:
        if pair[0] not in consensus_pairs:
            # if pair[0][0] >  min and pair[0][1] < max  or( pair[0][0] >  max and pair[0][1] > max+1  ):
            if pair[0][0] >  min and pair[0][1] < max:
                # print('     ',''.join(MAIN_STRUCT))
                # input()
                min=pair[0][0]
                max=pair[0][1]
                MAIN_STRUCT[min]='('
                MAIN_STRUCT[max]=')'

            else:
                f_output.write(''.join(MAIN_STRUCT) + '\n')
                temp_struct[pair[0][0]] = "("
                temp_struct[pair[0][1]] = ")"
                # List_compress.append(''.join(temp_struct))
                MAIN_STRUCT=temp_struct
                TEST_STRUCT=MAIN_STRUCT
                temp_struct=list(ROW_STRUCTS)

                min=pair[0][0]
                max=pair[0][1]
    if MAIN_STRUCT != TEST_STRUCT and  ''.join(MAIN_STRUCT) != ROW_STRUCTS:
        f_output.write(''.join(MAIN_STRUCT) + '\n')

    f_output.close()
    f_consensus.close()
    f_input.close()

if __name__=="__main__":
    main()
