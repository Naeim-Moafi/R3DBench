#!/usr/bin/env python
# -*- coding: utf-8 -*-
import re
import argparse
from argparse import RawTextHelpFormatter
import json
from JSONParser import *

def argument_parser():

    parser = argparse.ArgumentParser(description=__doc__, prog='ClaRNA_parser.py', formatter_class=RawTextHelpFormatter)
    parser.add_argument("-i", "--inputfile", dest="json_file", required=True,
                        help="A json file from ClaRNA.")
    parser.add_argument("-o", "--output", dest="output_directory",required=True,help="output directory.")
    parser.add_argument("-t", "--threshold", dest="threshold",required=False,default=0.5)

    args = parser.parse_args()
    
    inputfile = args.json_file
    output_directory = args.output_directory
    threshold = args.threshold
    return inputfile, output_directory, threshold



if __name__ == '__main__':
    
    inputfile, output_directory, threshold = argument_parser()
    threshold=float(threshold)
    parising_json_pipline(inputfile, output_directory, threshold);
