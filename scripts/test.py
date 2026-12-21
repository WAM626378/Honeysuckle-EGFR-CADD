import sys
print(sys.executable)

from rdkit import Chem
mol = Chem.MolFromSmiles("c1ccccc1")
print("环境测试通过！")