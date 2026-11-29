
# Datasets of interaction types
ALL_INTERATION_TYPES_RECIPROCAL=[ ('>>','<<'),('><','<>'),
                                  ('WW_cis','WW_cis'),('WW_tran','WW_tran'),
                                  ('HW_cis','WH_cis'),('WH_tran','HW_tran'),
                                  ('SW_cis','WS_cis'),('WS_tran','SW_tran'),
                                  ('SH_cis','HS_cis'),('HS_tran','SH_tran'),
                                  ('HH_cis','HH_cis'),('HH_tran','HH_tran'),
                                  ('SS_cis','SS_cis'),('SS_tran','SS_tran')]


ALL_INTERATION_TYPES_DIRECT = [ ##''' STACKINGS #''' 
                                  ('>>','>>'), ('<<', '<<'),('><','><'),('<>','<>'),
                                ##''' W EDGE #'''
                                  ('WW_cis','WW_cis'),('WW_tran','WW_tran'),
                                  ('WH_cis','WH_cis'),('WH_tran','WH_tran'),
                                  ('WS_cis','WH_cis'),('WS_tran','WS_tran'),
                                # #''' H EDGE #'''
                                  ('HW_cis','HW_cis'),('HW_tran','HW_tran'),
                                  ('HH_cis','HH_cis'),('HH_tran','HW_tran'),
                                  ('HS_cis','WS_cis'),('HS_tran','HS_tran'),
                                # #''' S EDGE #'''
                                  ('SW_cis','SW_cis'),('SW_tran','SW_tran'),
                                  ('SH_cis','SH_cis'),('SH_tran','SH_tran'),
                                  ('SS_cis','SS_cis'),('SS_tran','SS_tran')]


# INTERACTIONS_DICT = {'>>':'<<','><':'<>',
#                      '<<':'>>','<>':'><',
#                                   'WW_cis':'WW_cis','WW_tran':'WW_tran',
#                                   'HW_cis':'WH_cis','WH_tran':'HW_tran',
#                                   'WH_cis':'HW_cis','HW_tran':'WH_tran',
#                                   'SW_cis':'WS_cis','WS_tran':'SW_tran',
#                                   'WS_cis':'SW_cis','SW_tran':'WS_tran',
#                                   'SH_cis':'HS_cis','HS_tran':'SH_tran',
#                                   'HS_cis':'SH_cis','SH_tran':'HS_tran',
#                                   'HH_cis':'HH_cis','HH_tran':'HH_tran',
#                                   'SS_cis':'SS_cis','SS_tran':'SS_tran',
#                                   '?>>':'?<<','?><':'?<>',
#                                   '?<<':'?>>','?<>':'?><',
#                                   '?WW_cis':'?WW_cis','?WW_tran':'?WW_tran',
#                                   '?HW_cis':'?WH_cis','?WH_tran':'?HW_tran',
#                                   '?WH_cis':'?HW_cis','?HW_tran':'?WH_tran',
#                                   '?SW_cis':'?WS_cis','?WS_tran':'?SW_tran',
#                                   '?WS_cis':'?SW_cis','?SW_tran':'?WS_tran',
#                                   '?SH_cis':'?HS_cis','?HS_tran':'?SH_tran',
#                                   '?HS_cis':'?SH_cis','?SH_tran':'?HS_tran',
#                                   '?HH_cis':'?HH_cis','?HH_tran':'?HH_tran',
#                                   '?SS_cis':'?SS_cis','?SS_tran':'?SS_tran',
#                                   'H_789BR':'H_789BR','W_789BR':'W_789BR',
#                                   'S_789BR':'S_789BR','?H_0BR':'?H_0BR',
#                                   'W_0BR':'W_0BR','S_0BR':'S_0BR',
#                                   'H_1BR':'H_1BR','W_1BR':'W_1BR','S_1BR':'S_1BR',
#                                   'H_2BR':'H_2BR','W_2BR':'W_2BR','S_2BR':'S_2BR',
#                                   'W_345BR':'W_345BR','H_345BR':'H_345BR',
#                                   'S_345BR':'S_345BR','W_6BR':'W_6BR','H_6BR':'H_6BR',
#                                   'S_6BR':'S_6BR',
#                                   '?H_789BR':'?H_789BR','?W_789BR':'?W_789BR',
#                                   '?S_789BR':'?S_789BR','?H_0BR':'?H_0BR',
#                                   '?W_0BR':'?W_0BR','?S_0BR':'?S_0BR','?H_1BR':'?H_1BR',
#                                   '?W_1BR':'?W_1BR','?S_1BR':'?S_1BR','?H_2BR':'?H_2BR',
#                                   '?W_2BR':'?W_2BR','?S_2BR':'?S_2BR','?W_345BR':'?W_345BR',
#                                   '?H_345BR':'?H_345BR','?S_345BR':'?S_345BR',
#                                   '?W_6BR':'?W_6BR','?H_6BR':'?H_6BR','?S_6BR':'?S_6BR',
#                                   '?H_345BPh':'?H_345BPh','?S_345BPh':'?S_345BPh',
#                                   '?H_789BPh':'?H_789BPh','?W_789BPh':'?W_789BPh',
#                                   '?S_789BPh':'?S_789BPh', '?W_6BPh':'?W_6BPh','?H_6BPh':'?H_6BPh',
#                                   '?S_6BPh':'?S_6BPh','?H_0BPh':'?H_0BPh','?W_0BPh':'?W_0BPh',    
#                                   '?S_0BPh':'?S_0BPh','?H_1BPh':'?H_1BPh','?W_1BPh':'?W_1BPh',    
#                                   '?S_1BPh':'?S_1BPh','?H_2BPh':'?H_2BPh','?W_2BPh':'?W_2BPh',    
#                                   '?S_2BPh':'?S_2BPh','W_345BPh':'W_345BPh','H_345BPh':'H_345BPh',  
#                                   'S_345BPh':'S_345BPh','H_789BPh':'H_789BPh','W_789BPh':'W_789BPh',  
#                                   'S_789BPh':'S_789BPh','W_6BPh':'W_6BPh','H_6BPh':'H_6BPh',  
#                                   'S_6BPh':'S_6BPh','H_0BPh':'H_0BPh','W_0BPh':'W_0BPh',  
#                                   'S_0BPh':'S_0BPh','H_1BPh':'H_1BPh','W_1BPh':'W_1BPh',  
#                                   'S_1BPh':'S_1BPh','H_2BPh':'H_2BPh','W_2BPh':'W_2BPh',  
#                                   'S_2BPh':'S_2BPh',
#                                   }
INTERACTIONS_DICT = {'>>':'<<','><':'<>',
                     '<<':'>>','<>':'><',
                                  'WW_cis':'WW_cis','WW_tran':'WW_tran',
                                  'WH_cis':'HW_cis','WH_tran':'HW_tran',
                                  'WS_cis':'SW_cis','WS_tran':'SW_tran',
                                  'HW_cis':'WH_cis','HW_tran':'WH_tran',
                                  'HH_cis':'HH_cis','HH_tran':'HH_tran',
                                  'HS_cis':'SH_cis','HS_tran':'SH_tran',
                                  'SW_cis':'SH_cis','SW_tran':'WS_tran',
                                  'SH_cis':'HS_cis','SH_tran':'HS_tran',
                                  'SS_cis':'SS_cis','SS_tran':'SS_tran',
                                  }

BR_LIST=['H_789BR','W_789BR','S_789BR','?H_0BR','W_0BR','S_0BR','H_1BR','W_1BR','S_1BR','H_2BR','W_2BR',
'S_2BR','W_345BR','H_345BR','S_345BR','W_6BR','H_6BR','S_6BR']

BP_LIST=['W_345BPh','H_345BPh','S_345BPh','H_789BPh','W_789BPh','S_789BPh','W_6BPh','H_6BPh','S_6BPh',
'H_0BPh','W_0BPh','S_0BPh','H_1BPh','W_1BPh','S_1BPh','H_2BPh','W_2BPh','S_2BPh']

CANS=[('WW_cis','AU'),('WW_cis','GC'),('WW_cis','UA'),('WW_cis','CG'),
('WW_cis','GU'),('WW_cis','UG')]

STACKINGS=['>>','<<','<>','><']

NONCANS=['WW_cis','WW_tran','WH_cis','WH_tran','WS_cis','WS_tran','HW_cis','HW_tran','HH_cis','HH_tran','HS_cis','HS_tran',
'SW_cis','SW_tran','SH_cis','SH_tran','SS_cis','SS_tran',
]
