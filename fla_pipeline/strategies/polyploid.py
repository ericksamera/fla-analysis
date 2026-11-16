# fla_pipeline/strategies/polyploid.py

from typing import NoReturn


def get_polyploid_caller(strategy_name: str) -> NoReturn:
    raise NotImplementedError(
        f"Polyploid strategy '{strategy_name}' not implemented yet."
    )
