import re
from pathlib import Path

def test_every_cli_command_has_a_function():
    src = Path("main.py").read_text()
    choices = re.search(r'choices=\[(.*?)\]', src, re.S).group(1)
    cmds = re.findall(r'"(\w+)"', choices)
    assert len(cmds) >= 9
    for c in cmds:
        assert re.search(rf"^def {c}\(", src, re.M), f"command '{c}' has no function in main.py"
