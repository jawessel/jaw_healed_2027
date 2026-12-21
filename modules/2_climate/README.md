Steps:



\- these steps should be run on a compute cluster. note these steps take a long time, and therefore relevant outputs are provided in \~/intermediate\_model\_outputs/2\_climate/



\- move the "stitches" directory (the folder inside 1\_stitches/package\_files/) into wherever python packages in your conda environment are installed, e.g.: /home/.conda-username/envs/stitch-ba/lib/python3.9/site-packages/



\- move the "basd" directory (the folder inside 2\_bias\_correction/package\_files/) into wherever python packages in your conda environment are installed, e.g.: /home/.conda-username/envs/stitch-ba/lib/python3.9/site-packages/



\- alternatively, uncomment the following lines at the beginning of 1\_stitch.py and 2\_bias\_adjust.py (before importing stitches/basd):

import sys
from pathlib import Path
ext\_site\_pkg = Path("./package\_files/").resolve()
if str(ext\_site\_pkg) not in sys.path:
sys.path.append(str(ext\_site\_pkg))

import stitches (or import basd)



\- must download PGF data before running bias correction (see ./input\_data/PGF)



\- run 2\_bias\_adjust script.



\- run 3\_spatial\_aggregation scripts in order.

