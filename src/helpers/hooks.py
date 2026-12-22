from dataclasses import dataclass
from typing import Optional, Callable


@dataclass
class Hooks:
    on_loading: Optional[Callable[[str], None]] = None
    on_stat_change: Optional[Callable[[str], None]] = None
    on_warning: Optional[Callable[[str], None]] = None
    on_error: Optional[Callable[[Exception | str], None]] = None
