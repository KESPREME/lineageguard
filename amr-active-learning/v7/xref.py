import json,urllib.request,urllib.parse,sys
qs=["Biased sampling driven by bacterial population structure confounds machine learning prediction of antimicrobial resistance",
"Developing an in silico minimum inhibitory concentration panel test for Klebsiella pneumoniae",
"Optimising machine learning prediction of minimum inhibitory concentrations in Klebsiella pneumoniae",
"Piperacillin/tazobactam-resistant, cephalosporin-susceptible Escherichia coli bloodstream infections are driven by multiple acquisition of resistance across diverse sequence types",
"Reconciling the potentially irreconcilable? Genotypic and phenotypic amoxicillin-clavulanate resistance in Escherichia coli",
"Assessing computational predictions of antimicrobial resistance phenotypes from microbial genomes",
"Explainable Deep Learning Approach for Multilabel Classification of Antimicrobial Resistance With Missing Labels",
"Resistance to piperacillin/tazobactam in Escherichia coli resulting from extensive IS26-associated gene amplification of blaTEM-1",
"Extensive Gene Amplification as a Mechanism for Piperacillin-Tazobactam Resistance in Escherichia coli",
"Breaking Down the Breakpoints: Rationale for the 2022 Clinical and Laboratory Standards Institute Revised Piperacillin-Tazobactam Breakpoints Against Enterobacterales",
"Overview of changes in the Clinical and Laboratory Standards Institute Performance Standards for Antimicrobial Susceptibility Testing: M100 32nd and 33rd editions",
"Confidence-based prediction of antibiotic resistance at the patient level",
"Bridging generalizability and reproducibility in machine learning-based antimicrobial resistance prediction",
"Neural networks combining curated resistance genes and genome-wide annotations for antimicrobial resistance prediction",
"Predictive power of whole-genome sequencing for antimicrobial susceptibility of Klebsiella pneumoniae carbapenem cefepime",
"Estimating the effect of antimicrobial resistance genes on minimum inhibitory concentration in Escherichia coli",
"Carbapenem and cefoxitin resistance of Klebsiella pneumoniae strains associated with porin OmpK36 loss and DHA-1 beta-lactamase production",
"Learning with noisy labels Natarajan Dhillon Ravikumar Tewari",
"Making deep neural networks robust to label noise: a loss correction approach",
"Prediction of antimicrobial resistance in Gram-negative bacteria from whole-genome sequencing data Moradigaravand Escherichia coli",
"Uncovering species- and drug-class-specific antimicrobial resistance mechanisms from large-scale whole-genome sequencing data using discordance analysis and machine learning",
"Rationale for revised cefepime breakpoints Enterobacteriaceae susceptible-dose dependent CLSI 2014"]
import time
for q in qs:
    time.sleep(4)
    u='https://api.crossref.org/works?rows=2&select=DOI,title,container-title,issued,author&query.bibliographic='+urllib.parse.quote(q)
    try:
        r=json.load(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'mailto:research@example.org'}),timeout=30))
        for it in r['message']['items'][:1]:
            a=it.get('author',[{}])[0].get('family','?')
            print('Q:',q[:60],'\n  ->',it['DOI'],'|',it['title'][0][:110],'|',(it.get('container-title') or [''])[0],'|',it['issued']['date-parts'][0],'|',a)
    except Exception as e: print('ERR',q[:50],e)
