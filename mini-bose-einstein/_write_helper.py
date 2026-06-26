import os
BASE = r"F:\nano-everything\mini-pure-physics\16. mini-atomic-molecular\mini-bose-einstein"

def write(relpath, lines):
    path = os.path.join(BASE, relpath)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        for line in lines:
            f.write(line + "\n")
    print(f"  {relpath}: {len(lines)} lines")

print("Helper ready. Base:", BASE)
