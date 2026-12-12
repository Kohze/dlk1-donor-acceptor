"""Verify primary studies used to discuss mechanisms and alternative explanations."""
from concurrent.futures import ThreadPoolExecutor
import json
import re
from pathlib import Path
import requests

root=Path(__file__).resolve().parent
cache=root.parents[2]/"analysis_cache"/"companion_literature"
cache.mkdir(exist_ok=True)
terms={
    "bradley":"Alternative splicing of RNA triplets is often regulated and accelerates proteome evolution",
    "pineda":"Most human introns are recognized via multiple and tissue-specific branchpoints",
    "mercer":"Genome-wide discovery of human splicing branchpoints",
    "merkin":"Evolutionary dynamics of gene and isoform regulation in mammalian tissues",
    "barbosa":"Evolutionary dynamics of alternative splicing in vertebrate species",
    "nagnag":"Widespread occurrence of a subtle form of alternative splicing",
    "elongation":"Pre-mRNA splicing is facilitated by an optimal RNA polymerase II elongation rate",
    "slowpol":"A slow RNA polymerase II affects alternative splicing in vivo",
    "proximal":"Splice site proximity influences alternative exon definition",
    "tilgner":"Microfluidic isoform sequencing shows widespread splicing coordination in the human transcriptome",
    "humanliver":"Decoding human fetal liver haematopoiesis",
    "organogenesis":"The single-cell transcriptional landscape of mammalian organogenesis",
    "smartseq":"Full-length mRNA-Seq from single-cell levels of RNA and individual circulating tumor cells",
    "smartseq2":"Smart-seq2 for sensitive full-length transcriptome profiling in single cells",
    "umi":"Counting absolute numbers of molecules using unique molecular identifiers",
    "pseudorep":"Confronting false discoveries in single-cell differential expression",
    "leafcutter":"Annotation-free quantification of RNA splicing using LeafCutter",
    "majiq":"A new view of transcriptome complexity and regulation through the lens of local splicing variations",
    "noise":"Noisy splicing drives mRNA isoform diversity in human cells",
    "splicecode":"Deciphering the splicing code",
    "nova":"An RNA map predicting Nova-dependent splicing regulation",
    "rbp":"A large-scale binding and functional map of human RNA-binding proteins",
    "spliceai":"Predicting Splicing from Primary Sequence with Deep Learning",
    "qtl":"RNA splicing is a primary link between genetic variation and disease",
    "encode":"A comparative encyclopedia of DNA elements in the mouse genome",
    "capture":"High-throughput annotation of full-length long noncoding RNAs with capture long-read sequencing",
    "technical":"Technical and biological variation in RNA-seq data",
    "nicetto":"H3K9me3-heterochromatin loss at protein-coding genes enables developmental lineage specification",
    "kinetics":"Splicing kinetics and transcript release from the chromatin compartment limit the rate of Lipid A-induced gene expression",
    "stability":"Genome-wide determination of RNA stability reveals hundreds of short-lived noncoding transcripts in mammals",
    "crosstalk":"Splicing enhances recruitment of methyltransferase HYPB/Setd2 and methylation of histone H3 Lys36",
    "chromatin":"Regulation of alternative splicing by histone modifications",
    "ctcf":"CTCF-promoted RNA polymerase II pausing links DNA methylation to splicing",
    "ptbp":"An RNA code for the FOX2 splicing regulator revealed by mapping RNA-protein interactions in stem cells",
}

def fetch(item):
    key,title=item
    dest=cache/(key+".json")
    if dest.exists():
        return
    response=requests.get("https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                          params={"query":'TITLE:"'+title+'"',"format":"json","resultType":"core","pageSize":1},
                          timeout=30)
    response.raise_for_status()
    hits=response.json()["resultList"]["result"]
    normalize=lambda t: re.sub(r"[^a-z0-9]", "", t.lower())
    if hits and normalize(hits[0]["title"])==normalize(title):
        dest.write_text(json.dumps(hits[0],ensure_ascii=False),"utf8")
    else:
        print("No exact title match",key,flush=True)

if __name__=="__main__":
    with ThreadPoolExecutor(5) as pool:list(pool.map(fetch,terms.items()))
