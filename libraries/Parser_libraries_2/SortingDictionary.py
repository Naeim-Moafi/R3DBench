import string
lower_list=list(string.ascii_lowercase)
upper_list=list(string.ascii_uppercase)
numeric_list=[str(i) for i in range(10)]
numeric_numeric_list=[str(i) for i in range(100)]
upper_upper_list=[]
upper_lower_list=[]
lower_upper_list=[]
lower_lower_list=[]
for i in range(len(lower_list)):
    for j in range(len(lower_list)):
        upper_upper_list.append(upper_list[i]+upper_list[j])
        upper_lower_list.append(upper_list[i]+lower_list[j])
        lower_upper_list.append(lower_list[i]+upper_list[j])
        lower_lower_list.append(lower_list[i]+lower_list[j])
upper_numeric=[]
lower_numeric=[]
numeric_upper=[]
numeric_lower=[]
for i in range(len(numeric_list)):
    for j in range(len(lower_list)):
        numeric_upper.append(str(i)+upper_list[j])
        numeric_lower.append(str(i)+lower_list[j])
for i in range(len(lower_list)):
    for j in range(len(numeric_list)):
        upper_numeric.append(upper_list[i]+str(j))
        lower_numeric.append(lower_list[i]+str(j))
final_list=upper_list+lower_list+numeric_numeric_list+ \
           upper_upper_list+upper_lower_list+upper_numeric+\
           lower_upper_list+lower_lower_list+lower_numeric+\
           numeric_upper+numeric_lower
            
ID_Dict = {final_list[i]: i for i in range(len(final_list))}
ID_Dict_reverse={y: x for x, y in ID_Dict.items()}