# Load the ipydb debugger when the PyQt4 Gui is open
```
from PyQt4.QtCore import pyqtRemoveInputHook; import ipdb; pyqtRemoveInputHook(); 
ipdb.set_trace()
```