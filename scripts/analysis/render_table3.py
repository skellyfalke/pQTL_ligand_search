#!/usr/bin/env python3
"""Render Table 3 (receptor cis-pQTL audit), matching the
style of the 12_08_26 version: blue header, alternating white / pale-blue
rows, thin navy borders, centred text."""
import csv, plotly.graph_objects as go
from datetime import date

SRC = 'figures/receptor_cis_audit.tsv'
rows = list(csv.reader(open(SRC), delimiter='\t'))
hdr, data = rows[0], rows[1:]
hdr = ['Receptor', 'Receptor region', 'deCODE<br>max \u2212log\u2081\u2080(p)',
       'UKB-PPP<br>max \u2212log\u2081\u2080(p)', 'cis-pQTL<br>detected']
cols = list(zip(*data))

HEADER_FILL = '#b8cce4'
ROW_A, ROW_B = '#ffffff', '#dce6f1'
LINE = '#1f3864'
fills = [[ROW_A if i % 2 == 0 else ROW_B for i in range(len(data))]] * len(hdr)

fig = go.Figure(data=[go.Table(
    columnwidth=[110, 230, 170, 170, 120],
    header=dict(values=[f"<b>{h}</b>" for h in hdr],
                fill_color=HEADER_FILL, align='center',
                font=dict(color='#000000', size=19, family='Calibri'),
                height=44, line=dict(color=LINE, width=1)),
    cells=dict(values=cols, fill_color=fills, align='center',
               font=dict(color='#000000', size=17, family='Calibri'),
               height=38, line=dict(color=LINE, width=1)))])
fig.update_layout(margin=dict(l=4, r=4, t=4, b=4),
                  width=1500, height=44 + 38 * len(data) + 10)

out = f"figures/Table_3_receptor_cis_audit_{date.today().strftime('%d_%m_%y')}.png"
fig.write_image(out, engine='kaleido', scale=2)
print("saved", out, f"({len(data)} rows)")
