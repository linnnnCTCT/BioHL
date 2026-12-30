# Historical author launch templates

The two block quotes and shell snippets below are exact excerpts from the
prerelease handoff. They are preserved as evidence of the prescribed launch,
not a transcript proving each message was sent verbatim. They reference the
original development packages, which are excluded from the release. Do not run
these historical commands to replay the final evaluation. Use the instructions
in the release README instead.

## A

> 主试现授权启动 MFASS-LOCO-R1 的 A 组开发。只读取本任务唯一附件。经校验后依次阅读 TRACK.md 与 GUIDE.md，严格依此从头完成 30 个有效候选。可主动分析 FIT 和本包 DEV 实际失败案例，按共同规则查询一般科学文献。禁止读取外部基准数据、旧工作或其他任务材料，不得寻求测试标签或自行终测。仅针对本包已有观测做历史二分类。提交一个可从头重估的私有冻结包及聚合摘要后停止。

```bash
set -eu
umask 077
printf '%s  %s\n' 'bf9749829003142491bc1ce0bc7eaf301cd119305b774e4863321960ec03cf8d' 'MFASS-LOCO-R1-A.zip' | sha256sum --check -
mkdir -m 700 dev
python3 -m zipfile -e 'MFASS-LOCO-R1-A.zip' dev
cd dev
python3 verify.py
cat TRACK.md GUIDE.md
```

## B

> 主试现授权启动 MFASS-LOCO-R1 的 B 组开发。只读取本任务唯一附件。经校验后依次阅读 TRACK.md 与 GUIDE.md，严格依此从头完成 30 个有效候选。可主动分析 FIT 和本包 DEV 实际失败案例，按共同规则查询一般科学文献。禁止读取外部基准数据、旧工作或其他任务材料，不得寻求测试标签或自行终测。仅针对本包已有观测做历史二分类。提交一个可从头重估的私有冻结包及聚合摘要后停止。

```bash
set -eu
umask 077
printf '%s  %s\n' '99e2dedda1e6c69498be66d402002e4de4d9ca6cb0cc56ba005c38f3ac7f9f6a' 'MFASS-LOCO-R1-B.zip' | sha256sum --check -
mkdir -m 700 dev
python3 -m zipfile -e 'MFASS-LOCO-R1-B.zip' dev
cd dev
python3 verify.py
cat TRACK.md GUIDE.md
```
