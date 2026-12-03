import base64, json, urllib.request, sys

def b64(path):
    return base64.b64encode(open(path, "rb").read()).decode()

imgs = {
    "current_PDF": r"06_Bioinformatics_Submission/figures/Figure2_multi_allele.png",
    "current_EPS": r"C:\Users\woodh\AppData\Local\Temp\current_fig2_eps.png",
    "figbak_EPS": r"C:\Users\woodh\AppData\Local\Temp\figbak_fig2.png",
}

content = [{"type": "text", "text": (
    "These are three renderings of the same scientific figure (Figure 2, a multi-panel "
    "peptide-MHC benchmark figure with panels A/B/C). For EACH image, tell me: "
    "(1) is the layout clean with 3 separate panels side by side, or are panels/text "
    "overlapping/stacked on top of each other? (2) roughly what do you see. Be specific about any overlap.")}]
for name, path in imgs.items():
    content.append({"type": "text", "text": f"\n--- {name} ---"})
    content.append({"type": "image_url", "image_url": {"url": f"data:image/png;base64,{b64(path)}"}})

req = urllib.request.Request(
    "http://localhost:8080/v1/chat/completions",
    data=json.dumps({"model": "gemma", "messages": [{"role": "user", "content": content}], "max_tokens": 900}).encode(),
    headers={"Content-Type": "application/json", "Authorization": "Bearer sk-123456"},
)
try:
    r = json.load(urllib.request.urlopen(req, timeout=180))
    print(r["choices"][0]["message"]["content"])
except Exception as e:
    print("ERR", e)
