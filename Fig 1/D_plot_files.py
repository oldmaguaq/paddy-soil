import pandas as pd

curve={'D_SO4→SO3':'-0.4','D_SO3→H2S':'-0.8','A_SO4→SO3':'-0.2','A_SO3→H2S':'-0.6','S4O6→S2O3':'-0.2','S2O3→H2S':'-0.4','S/Sn→H2S':'-0.2','S2O3→SO4':'-0.6','S2O3→SO3':'-0.4','SO3→SO4':'-0.2','S2O3→S4O6':'-0.2','H2S→S/Sn':'-0.2'}

a=pd.read_csv('D_transcript_data.txt', sep='\t', index_col=0)
with open('D_edge.txt','w') as f:
	f.write('from\tto\twidth\tcurvature\tday\n')
	for i in a.index.to_list():
		for j in a.columns.to_list():
			try:
				from_item=j.split('_')[1].split('→')[0]
				to_item=j.split('_')[1].split('→')[1]
			except:
				from_item=j.split('→')[0]
				to_item=j.split('→')[1]
			width=a.loc[i,j]/1000
			curvature=curve[j]
			f.write(from_item+'\t'+to_item+'\t'+str(width)+'\t'+curvature+'\t'+i+'\n')
