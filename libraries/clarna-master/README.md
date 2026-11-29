ClaRNA 3.0
===========================================================

--save-graph=some-file.json

command:
pyhton clarna.py -i input_file --save-graph=output_file_name.json

then you can use clarna_parser for having answer in more common format 
for using clarna you need to install additional packages which are mentioned below. 

-----------------------------------------------------------

Save-scores is option used only for debugging/development purposes.

If you want to save output of clarna in JSON format use --save-graph=some-file.json option.

To my knowledge the clarna library (files in lib directory) are the same in repo and on the web server.

ClaRNA requires:

sudo pip install simplejson==2.6.1 networkx==1.8.1 scipy

[!] somehow I could not install scipy via pip. I run sudo apt-get install python-scipy.

See a repo of ClaRNA for more!

------------------------------------------------------------
If  you do not have biopython on your system already  you have to install biopython version 1.68 with following command

pip install biopython==1.68

later versions are not compatible with python2 which is used for writing clarna

============================================================

** the verions of libraries are really important, please make sure you installed abovementioned libraries.

