# OriginPro 2021 单点修改实验记录

本记录独立于 OriginSci 原生执行流程。实验在没有 Origin 的环境中对一个已知模板的副本做等长替换，再由作者在 Windows 的 OriginPro 2021 打开。仅此柱状图通过界面核验。未使用原生保存接口，不将二进制试验标为 origin_native，也不作为生产交付路径。

## 从 PowerPoint 到独立核验

1. 在本地将 PPTX 当作 ZIP 打开。按照 ppt/presentation.xml 的 sldId 和关系文件确定真实页序，再通过各页 oleObj 的关系定位 ppt/embeddings。忽略外链，不激活对象。按页码和对象序号命名，保留原 OLE。
2. 用 SheetJS CFB 读取 OLE。对 Contents 起始的 CPYUA 文件头记录候选 OPJU，OlePres000 单独保留作预览。用 Python olefile 独立读流，逐字节比对候选文件。此次 22 页中 63 个候选均与原流一致。不能由此推断所有工程均可编辑。
3. 单点试验使用另行提供的独立三柱模板。先对照工作表、相邻行、列标识和已知值。该样本的 B 列三个小端双精度数从零基 532、543、554 字节开始。偏移、间隔、编码只属于这个版本的这个文件。压缩区、公式、变长字符串及未知记录不适用。
4. 仅在脱敏测试副本上操作。先独立记录原件 SHA-256、偏移和相邻值，写入模拟值并另存。下列函数要求调用者提供已核实的三行布局。切勿仅靠数值搜索推断列位置。

```python
from pathlib import Path
import hashlib
import math
import struct

def trial(src, dst, digest, offsets, expected, replacement):
    raw = Path(src).read_bytes()
    if hashlib.sha256(raw).hexdigest() != digest or not raw.startswith(b"CPYUA "):
        raise ValueError("Unexpected source")
    if len(offsets) != 3 or len(expected) != 3 or not math.isfinite(replacement):
        raise ValueError("Invalid test parameters")
    end = 17
    for pos, val in zip(offsets, expected):
        if pos < end or not math.isfinite(val) or raw[pos:pos+8] != struct.pack("<d", val):
            raise ValueError("Layout mismatch")
        end = pos + 8
    i = offsets[0]
    patched = raw[:i] + struct.pack("<d", replacement) + raw[i+8:]
    if patched == raw:
        raise ValueError("No change")
    with Path(dst).open("xb") as out:
        out.write(patched)
    check = Path(dst).read_bytes()
    if check != patched or struct.unpack_from("<d", check, i)[0] != replacement:
        raise IOError("Readback failed")
    return hashlib.sha256(check).hexdigest()
```

5. 检查文件长度、目标区间以外全部字节、回传文件和生成副本完全一致。再用 Origin 打开副本，检查数据表、图形、标签和其他序列。此次截图显示第一柱与标签同步变为模拟值 −4.35，另两柱及版式保留。未单独验证工作表截图及重新保存后再次打开。内嵌缩略图可能仍是旧图。
6. 若打开报错或出现不一致，弃用副本，从原件通过 Origin 原生接口重做并重新核验。模拟值不得进入论文或分析。不要提交工程、PPT、实验数据、私有路径或审稿记录。
