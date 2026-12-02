"""Measure the edges of aligned axes in the finished article panels."""
from pathlib import Path
import json


def require_matplotlib_panel_alignment(fig, axes, panel_ids, row_groups=(), column_groups=(),
                                       json_out=None, tolerance_pt=1.5, strict=True):
    fig.canvas.draw()
    scale = 72 / fig.dpi
    assert len(panel_ids) == len(axes)
    boxes = {name: [float(z) * scale for z in ax.get_window_extent().extents]
             for name, ax in zip(panel_ids, axes)}
    differences = []
    for label, groups, edges in (("row",row_groups,(1,3)),("column",column_groups,(0,2))):
        for group in groups:
            for edge in edges:
                positions = [boxes[name][edge] for name in group]
                differences.append({"axis":label,"panels":group,"edge":edge,
                                    "difference_pt":max(positions) - min(positions)})
    report = {"boxes_pt":boxes,"edges":differences,"tolerance_pt":tolerance_pt}
    if json_out:
        Path(json_out).write_text(json.dumps(report,indent=2),encoding="utf8")
    if strict and any(row["difference_pt"] > tolerance_pt for row in differences):
        raise ValueError("Aligned panels have different printed edges. See the layout report.")
    return report
