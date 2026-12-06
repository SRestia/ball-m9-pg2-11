# 十一阶射影平面上的最大 9-弧

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24887311.svg)](https://doi.org/10.5281/zenodo.24887311)

[英文工作论文](paper/ball-m9.pdf) · [LaTeX 源码](paper/ball-m9.tex) · 预印本：[doi:10.5281/zenodo.24887311](https://doi.org/10.5281/zenodo.24887311) · [完整中文证明](docs/proof.zh.md) · [复算说明](BUILD.md)

在十一元域的射影平面中选点，每条直线上最多允许九个入选点。89 点的例子早已存在，Ball 的界表将最大值列为 89 至 90。本文排除 90 点，确定 $m_9(2,11)=89$。[Ball 的弧界表](https://web.mat.upc.edu/simeon.michael.ball/codebounds.html)

若选出 90 点，其余 43 点就必须与每条直线至少相交三次。利用 Ball 的 43 点下界，稿件在线束上构造具有三个缺项的多项式，按最长割线分类，排除所有情形；另给一个可直接验证的 44 点三重阻塞集。因此三重阻塞集的最小基数为 44，也不存在十一元域上的 $[90,3,81]$ 线性码。Braun 已证明假想的 90 点弧只有平凡自同构，正文保留了独立于该结果的最后一步。[相关文献](verification/literature.md)

Shuo Zhang 组织并发布这项 AI 辅助研究。GPT 提出不存在性证明路线，Claude 将其扩写为详细证明、组织找错并补充计算，GPT 复核论证并整理英文稿。纸笔证明已完成项目内部审读，尚待外部同行评审。Python 程序复核有限算术；本仓库提供的证明形式为书面论证。
