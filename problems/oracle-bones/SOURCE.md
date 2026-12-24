# 甲骨文资料从哪来

**来源：** [OBIMD](https://huggingface.co/datasets/KLOBIP/OBIMD)（Oracle Bone Inscriptions Multi-modal Dataset），作者 Bang Li、Donghao Luo、Yujie Liang 等。论文：[arXiv 2407.03900](https://arxiv.org/abs/2407.03900)，正式发表于 [Scientific Data 13, 681 (2026)](https://doi.org/10.1038/s41597-026-06967-0)。

**许可：** 数据集页面标的是 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。

**这里用了什么，改了什么：**

| 位置 | 内容 | 改动 |
|---|---|---|
| `data/corpus.json` | 10077 片的片号和每条卜辞的字 | 把编号换成对应的今字，没有今字的写成 `[编号前五位]` |
| `data/places.json` | 没有今字的字在拓片上的位置 | 只留了这一部分 |
| `glyphs/` | 8 个字的字形图 | 没有改 |
| `sightings/` | 同样 8 个字在拓片上的样子 | 从拓片里裁出小图，拼成一张 |

完整的拓片不在这个仓库里。`tools/picture.py` 用到时才从原数据集取。

**有两处没说清，如实写在这里：**

- 数据集页面的源文件里，有一段被隐藏的旧文字写着“仅限学术研究，商用要作者特别许可”，和现在标的 CC BY 4.0 不一致。商用前请先问数据集作者。
- 论文说拓片主要取自《甲骨文合集》，另有一部分取自《殷墟花园庄东地甲骨》。我们没有找到原书图片授权的说明。

如果你是权利人，觉得这里的图片不该放，请开一个 Issue，我们会撤下。
