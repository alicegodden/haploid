# Title: Pedigree analysis of F0-F3 generation samples
# Author: Dr. Alice M. Godden

# build_pedigree_standalone_with_f0_pairs.py
import pandas as pd
import networkx as nx
import json
import re
import os

# === INPUTS ===
INPUT_HTML = "simple_pedigree.xlsx"   # Excel file used for HTML generation
INPUT_CSV = "simple_pedigree_with_files_dec.xlsx"                               # Optional Excel file for CSV only (None = use same as HTML)
OUT_HTML = "pedigree_standalone_with_f0_pairs_jan26.html"
OUT_CSV = "f0_pairs_families_dec.csv"

# === FUNCTIONS ===
def load_and_normalize(path):
    df = pd.read_excel(path, sheet_name=0, engine='openpyxl')

    # Ensure essential columns exist
    for col in ['SMID', 'Mother', 'Father', 'Generation']:
        if col in df.columns:
            df[col] = df[col].astype(str).str.strip().fillna('').replace({'nan': '', 'NaN': ''})
        else:
            df[col] = ''

    # Standardize
    df['SMID'] = df['SMID'].astype(str).str.upper()
    df['Mother'] = df['Mother'].astype(str).str.upper()
    df['Father'] = df['Father'].astype(str).str.upper()
    df['Generation'] = df['Generation'].astype(str).str.upper().replace({'': 'F0'})

    # Ensure 'File' column exists (optional, preserve original value)
    if 'File' not in df.columns:
        df['File'] = ''

    return df


def fix_generation(df):
    def correct_generation(smid, gen):
        if re.match(r'^(CC|LL)\d+', str(smid)):
            return 'F2'
        return gen
    df['Generation'] = df.apply(lambda r: correct_generation(r['SMID'], r['Generation']), axis=1)
    return df

def build_graph(df):
    G = nx.DiGraph()
    for _, row in df.iterrows():
        smid = row['SMID']
        gen = row['Generation'] if row['Generation'] not in ('','NAN') else 'F0'
        gender = 'unknown'
        if isinstance(smid,str) and smid.endswith('M'):
            gender = 'male'
        elif isinstance(smid,str) and smid.endswith('F'):
            gender = 'female'
        G.add_node(smid, generation=gen, gender=gender,
                   mother=row['Mother'] or 'NA', father=row['Father'] or 'NA')

    for _, row in df.iterrows():
        child = row['SMID']
        mother = row['Mother'] if row['Mother'] not in ('','NAN','NA','NONE') else None
        father = row['Father'] if row['Father'] not in ('','NAN','NA','NONE') else None
        gen = row['Generation'] if row['Generation'] not in ('','NAN') else 'F0'

        # Handle parent-pair as intermediate node if same
        if mother and father and mother==father:
            pair_id = f"{mother}_PAIR"
            G.add_node(pair_id, generation=gen, gender='pair', mother=mother, father=father)
            G.add_edge(mother, pair_id)
            G.add_edge(pair_id, child)
        else:
            for parent in (mother, father):
                if parent and parent not in ('NA','NAN',''):
                    if parent not in G:
                        G.add_node(parent, generation='F0', gender='unknown')
                    G.add_edge(parent, child)
    return G

def compute_positions(G):
    gen_order = ['F0','F1','F2','F3','F4']
    gen_levels = {g:i for i,g in enumerate(gen_order)}
    level_nodes = {}
    for n,d in G.nodes(data=True):
        gen = d.get('generation','F0')
        level = gen_levels.get(gen,0)
        level_nodes.setdefault(level,[]).append(n)
    x_spacing, y_spacing = 120, 140
    pos = {}
    for level, nodes in level_nodes.items():
        for i,node in enumerate(sorted(nodes)):
            pos[node] = (i*x_spacing, -level*y_spacing)
    # add nodes missing generation
    others = [n for n in G.nodes() if n not in pos]
    for i,node in enumerate(others):
        pos[node] = (i*x_spacing, -(len(gen_order)+1)*y_spacing)
    return pos

def export_f0_pair_csv(G, df, out_csv):
    """Export F0 parent pairs CSV, including File info for each sample."""
    import csv

    # Create mapping SMID → File (empty dict if 'File' column missing)
    smid_to_file = df.set_index('SMID')['File'].to_dict()


    # Find all true F0 nodes
    f0_nodes = [n for n, d in G.nodes(data=True) if d.get('generation', 'F0') == 'F0']

    # Build all F0 parent pairs
    f0_pairs = set()
    for n in G.nodes():
        d = G.nodes[n]
        m = d.get('mother')
        f = d.get('father')
        if m in f0_nodes and f in f0_nodes:
            f0_pairs.add((m, f))

    def get_descendants_by_gen(start_nodes, gen_target):
        descendants = set()
        stack = list(start_nodes)
        while stack:
            node = stack.pop()
            for child in G.successors(node):
                child_gen = G.nodes[child].get('generation', 'F1')
                if child_gen == gen_target:
                    descendants.add(child)
                stack.append(child)
        return sorted(descendants)

    with open(out_csv, 'w', newline='', encoding='utf-8') as fh:
        writer = csv.writer(fh)
        writer.writerow(['F0 Parent Pair','F1 Descendants (File:SMID)','F2 Descendants (File:SMID)','F3 Descendants (File:SMID)'])
        for m, f in sorted(f0_pairs):
            def fmt(desc_list):
                return "; ".join([f"{smid_to_file.get(d,'NA')}:{d}" for d in desc_list])
            f1 = get_descendants_by_gen([m, f], 'F1')
            f2 = get_descendants_by_gen([m, f], 'F2')
            f3 = get_descendants_by_gen([m, f], 'F3')
            # Include File info for F0 parents as well
            f0_label = f"{smid_to_file.get(m,'NA')}:{m}_{smid_to_file.get(f,'NA')}:{f}"
            writer.writerow([f0_label, fmt(f1), fmt(f2), fmt(f3)])

    print(f"Wrote F0 parent pairs CSV: {out_csv}")

def build_html(data_for_html, csv_text):
    html_template = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Pedigree Standalone</title>
<script src="https://cdn.plot.ly/plotly-2.33.0.min.js"></script>
<style>
body{font-family:Arial,Helvetica,sans-serif;margin:0}
header{background:#0b6978;color:#fff;padding:12px}
h1{margin:0;font-size:20px}
#plot{width:100%;height:80vh}
.links{padding:12px;text-align:center}
a{margin:0 8px;color:#0b6978;font-weight:600;text-decoration:none}
a:hover{text-decoration:underline}
.muted{color:#666;font-size:0.9rem;text-align:center;padding-bottom:8px}
</style>
</head>
<body>
<header><h1>Interactive Pedigree Viewer — Standalone</h1></header>
<div class="muted">Click nodes to highlight descendants. Hover for details.</div>
<div id="plot"></div>
<div class="links">
<a id="downloadCSV" href="#" download="f0_pairs_families.csv">Download Families CSV</a>
<a id="downloadHTML" href="#" download="pedigree_graph.html">Download Graph HTML</a>
</div>
<script>
const dataset=__DATA__;
const nodes=dataset.nodes;
const edges=dataset.edges;
const color_map=dataset.color_map||{};
const byId={}; nodes.forEach(n=>{byId[n.id]=n;});

const edge_x=[], edge_y=[];
edges.forEach(pair=>{
  let p=pair[0], c=pair[1];
  let pa=byId[p], ch=byId[c];
  if(!pa || !ch) return;
  edge_x.push(pa.x,ch.x,null);
  edge_y.push(pa.y,ch.y,null);
});

const node_x=nodes.map(n=>n.x);
const node_y=nodes.map(n=>n.y);
const node_color=nodes.map(n=>color_map[n.generation]||'gray');
const node_text=nodes.map(n=>'Name: '+n.id+'<br>Generation: '+n.generation+'<br>Mother: '+n.mother+'<br>Father: '+n.father);
const node_symbol=nodes.map(n=>{
  if(n.gender==='male') return 'square';
  if(n.gender==='female') return 'circle';
  if(n.gender==='pair') return 'diamond';
  return 'circle';
});
const node_ids=nodes.map(n=>n.id);

const figData=[
  {x:edge_x,y:edge_y,mode:'lines',line:{color:'black'},hoverinfo:'none'},
  {x:node_x,y:node_y,mode:'markers',text:node_text,hoverinfo:'text',
   marker:{size:14,color:node_color,symbol:node_symbol},customdata:node_ids}
];

const layout={title:'Pedigree Plot (Click node to highlight descendants)',
xaxis:{showgrid:false,zeroline:false,showticklabels:false},
yaxis:{showgrid:false,zeroline:false,showticklabels:false},
height:800};

Plotly.newPlot('plot',figData,layout);

const childrenMap={};
edges.forEach(pair=>{
  let p=pair[0], c=pair[1];
  if(!childrenMap[p]) childrenMap[p]=[];
  childrenMap[p].push(c);
});

function getDescendants(id){
  let result=new Set();
  let stack=[id];
  while(stack.length){
    let cur=stack.pop();
    let kids=childrenMap[cur]||[];
    for(let k of kids){
      if(!result.has(k)){result.add(k); stack.push(k);}
    }
  }
  return result;
}

let plotEl=document.getElementById('plot');
plotEl.on('plotly_click',data=>{
  let clicked=data.points[0].customdata;
  let desc=getDescendants(clicked);
  desc.add(clicked);
  let newColors=nodes.map(n=>desc.has(n.id)?'red':(color_map[n.generation]||'gray'));
  Plotly.restyle(plotEl,{'marker.color':[newColors]},[1]);
});

const csvText=__CSV__;
document.getElementById('downloadCSV').href='data:text/csv;charset=utf-8,'+encodeURIComponent(csvText);
document.getElementById('downloadHTML').href='data:text/html;charset=utf-8,'+encodeURIComponent(document.documentElement.outerHTML);
</script>
</body>
</html>"""
    return html_template.replace("__DATA__", json.dumps(data_for_html)).replace("__CSV__", json.dumps(csv_text))

# === MAIN ===
def main():
    # Determine which Excel file to use for CSV generation
    input_for_csv = INPUT_CSV if INPUT_CSV else INPUT_HTML

    # Check files
    if not os.path.exists(INPUT_HTML):
        raise FileNotFoundError(f"HTML input Excel not found: {INPUT_HTML}")
    if not os.path.exists(input_for_csv):
        raise FileNotFoundError(f"CSV input Excel not found: {input_for_csv}")

    # Load HTML file
    df_html = load_and_normalize(INPUT_HTML)
    df_html = fix_generation(df_html)
    G_html = build_graph(df_html)
    pos = compute_positions(G_html)

    # Load CSV file (may be same or different)
    df_csv = load_and_normalize(input_for_csv)
    df_csv = fix_generation(df_csv)
    G_csv = build_graph(df_csv)
    export_f0_pair_csv(G_csv, df_csv, OUT_CSV)

    # Prepare HTML
    color_map = {"F0": "lightblue", "F1": "lightgreen", "F2": "orange", "F3": "pink", "F4": "violet"}
    nodes_out = []
    for n in G_html.nodes():
        d = G_html.nodes[n]
        x, y = pos.get(n,(0,0))
        nodes_out.append({"id":n,"generation":d.get("generation","F0"),
                          "mother":d.get("mother","NA"),"father":d.get("father","NA"),
                          "gender":d.get("gender","unknown"),"x":x,"y":y})
    edges_out = [[a,b] for a,b in G_html.edges()]

    with open(OUT_CSV,'r',encoding='utf-8') as fh:
        csv_text = fh.read()

    html_out = build_html({"nodes": nodes_out, "edges": edges_out, "color_map": color_map}, csv_text)
    with open(OUT_HTML,'w',encoding='utf-8') as fh:
        fh.write(html_out)

    print("Wrote:", OUT_HTML)
    print("Wrote:", OUT_CSV)
    print("Nodes:", len(nodes_out), "Edges:", len(edges_out))

if __name__=="__main__":
    main()

