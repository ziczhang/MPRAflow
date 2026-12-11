# Modified in the ziczhang/MPRAflow maintenance fork.
import sys
import pickle
import pandas as pd
from collections import Counter
from itertools import chain
import pyarrow
from matplotlib import pyplot as plt
import seaborn
import re

pref=sys.argv[1]
enh_bc=sys.argv[2]
count_table=sys.argv[3]


lab_opt="TRUE"

#enh_bc=pref+'_coords_to_barcodes.pickle'
#count_table=pref+'_barcodes_per_candidate-no_repeats-no_jackpots.feather'

cov_thresh=sys.argv[4]
cov_frac=sys.argv[5]
label_file = pd.read_csv(sys.argv[6], header=None, sep='\t', dtype=str, keep_default_na=False)
label_file.columns = ['coord', 'label']
if len(label_file) and tuple(label_file.iloc[0].str.lower()) == ('coord', 'label'):
    label_file = label_file.iloc[1:]
if label_file.coord.duplicated().any():
    raise ValueError("Duplicate CRE identifier in label file")

# Step 2: Assign each barcode if exactly one CRE meets the minimum support count and fraction.
def covered_no_perm(min_threshold, min_frac, mydict):
    totals = Counter(chain.from_iterable(mydict.values()))
    assigned = {}
    duplicates = set()
    for coord, barcodes in mydict.items():
        for barcode, support in Counter(barcodes).items():
            if support >= int(min_threshold) and support / totals[barcode] >= float(min_frac):
                if barcode in assigned:
                    duplicates.add(barcode)
                else:
                    assigned[barcode] = coord
    result = {coord: set() for coord in mydict}
    for barcode, coord in assigned.items():
        if barcode not in duplicates:
            result[coord].add(barcode)
    return result

#takes in a pandas series count dataframe and plots the coverage coloring by type of control sequence
# Step 3: Plot barcode counts per CRE.
def create_lib_plots(c_obj, plot_name, sum_name,lab_opt="FALSE"):
    #change counter to dataframe
    df=c_obj
    #df = pd.DataFrame.from_dict(c_obj,orient='index').reset_index()
    #print(df)
    lab_opt="TRUE"
    #add label column for 'class'
    if lab_opt =="TRUE":
        
        #label=[]
        #for i in df.coord:
        #    tmp=(str.split(str(i),'_C:')[0])
        #    label.append(str(str.split(str(tmp),'_r')[0]))
        labels=label_file
        df=pd.merge(df,labels,on='coord')
        #df['label']=label
        df=df.sort_values(['label','n_barcodes'])
        print('sorted df')
        print((df.head()))
        #plot
        #a4_dims = (11.7, 8.27)
        plt.figure(figsize=(16, 6))
        p = plt.gca()
        if len(df):
            seaborn.violinplot(data=df,x="label", y="n_barcodes",dodge=False, ax=p)
        #p=seaborn.barplot(data=df,x="coord", y="n_barcodes",hue="label",dodge=False)
        print('name')
        print(plot_name)
        #p.set(xticklabels=[])
        fig=p.get_figure()
        fig.savefig(plot_name)
    else:
        plt.figure(figsize=(16, 6))
        violinplot
        p = plt.gca()
        if len(df):
            seaborn.violinplot(data=df,x="label", y="n_barcodes",dodge=False, ax=p)
        #p=seaborn.barplot(data=df,x="coord", y="n_barcodes",dodge=False)
        #p.set(xticklabels=[])
        fig=p.get_figure()
        fig.savefig(plot_name)

    print('desc')
    print((df.describe))
    #summary=pd.DataFrame(df.describe)
    #summary.to_csv(sum_name, index=False,)
    df.describe().to_csv(sum_name)

#plot original data
create_lib_plots(pd.read_feather(count_table),pref+"_original_counts.png","original_count_summary.txt","TRUE")
#filter and plot new data
dic=pickle.load(open(enh_bc,'rb'), encoding='latin1')
filtered_dict=covered_no_perm(cov_thresh,cov_frac, dic)

#new counts
filtered_counts=(pd.Series({k: len(v) for k, v in filtered_dict.items()}, name='n_barcodes', dtype='int64').rename_axis('coord').reset_index())
print('filter')
print(filtered_counts)
create_lib_plots(filtered_counts, pref+"_filtered_counts.png","filtered_count_summary.txt","FALSE")
pickle.dump(filtered_dict,open(pref+"_filtered_coords_to_barcodes.pickle","wb"))









