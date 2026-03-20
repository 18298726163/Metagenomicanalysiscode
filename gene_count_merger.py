# Merge gene count tables from multiple samples
import pandas as pd
import os

# Initialize output list
out = []

# Read all count files
for i in os.listdir('E:/count'):
    sample_name = i.replace(".count", "")
    temp_df = pd.read_csv(f'E:/count/{i}', sep='\t')
    
    # Parse gene and count columns
    parsed = temp_df['gene\tcount'].str.split('\t', expand=True)
    new_df = pd.DataFrame({
        'gene': parsed[0],
        sample_name: parsed[1]
    }).set_index('gene')
    
    out.append(new_df)

# Merge all samples and fill missing values
result = pd.concat(out, join='outer', axis=1)
result = result.fillna(0)

# Save final merged table
result.to_csv('E:/count/merged_gene_count_matrix.csv', sep='\t')