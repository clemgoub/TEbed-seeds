"""Config helpers shared by the stage runners."""
from __future__ import annotations


def drop_excluded(tools: list[str], cfg: dict) -> list[str]:
    """Return `tools` without the ids listed under `exclude_tools`, order kept.

    An id that matches no tool raises an error. With a silent no-op, a typo
    in the config would keep the tool in the run and print nothing about it.
    """
    excluded = cfg.get("exclude_tools") or []
    if isinstance(excluded, str):
        excluded = [excluded]
    unknown = sorted(set(excluded) - set(tools))
    if unknown:
        raise ValueError(f"exclude_tools names unknown tool(s): {unknown}; "
                         f"known: {sorted(tools)}")
    return [t for t in tools if t not in set(excluded)]
