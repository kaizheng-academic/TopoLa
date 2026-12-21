from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'src'/'spatial'))
from benchmark import run
if __name__=='__main__':
    run('GraphST')
