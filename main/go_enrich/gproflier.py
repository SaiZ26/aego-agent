import requests
import json

def get_go_enrichment(gene,specie,pval=0.05,highlight=True,all_results=False):
    url = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
    headers = {"Content-Type": "application/json"}
    payload = {
        "organism": specie,
        "query": gene,
        "sources": ["GO:BP", "GO:MF", "GO:CC"],
        "user_threshold": pval,
        'significance_threshold_method': "fdr",
        "ordered":False,
        'no_evidences': False,
        'no_iea': False,
        "domain_scope": "annotated",
        "highlight": highlight,
        "all_results": all_results,
        "numeric_ns":"ENTREZGENE_ACC"
    }

    response = requests.post(url, headers=headers, data=json.dumps(payload))
    if response.status_code != 200:
        raise RuntimeError(response.text)
    return response.json().get("result", [])