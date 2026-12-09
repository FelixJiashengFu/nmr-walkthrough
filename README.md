# nmr-walkthrough

**点一下，动一步的 NMR 解谱讲解。** 一个 MCP 服务器加一个 Skill，让你的编程助手把核磁解谱题做成可以点击推进的双语网页：每点一下，谱图放大并高亮一个信号，结构多长出一块，旁边给出"观察、依据、结论、核对"四句讲解。

**Click-to-advance NMR walkthroughs.** An MCP server plus a skill that make your coding agent explain an NMR structure problem as a bilingual web page: each click zooms into one signal, grows the structure by one piece and shows four short beats (Observe, Rule, So, Check).

## 目录 / Contents

1. [三个部件怎么配合](#三个部件怎么配合--how-the-parts-fit) / How the parts fit
2. [完整流程](#完整流程--the-whole-process) / The whole process
3. [真实性：三道关](#真实性三道关--real-data-three-gates) / Real data: three gates
4. [长什么样](#长什么样--what-it-looks-like) / What it looks like
5. [示例](#示例--examples) / Examples
6. [安装](#安装--install) / Install
7. [使用](#使用--use) / Use
8. [文件](#文件--files) / Files

## 三个部件怎么配合 / How the parts fit

```
 你的谱图 / 峰表            Skill（讲解方法）           MCP 服务器 / 命令行            一个 HTML 页面
 或有出处的实测数据   ──▶   助手写出 JSON 描述   ──▶   validate → audit → build   ──▶  点一下动一步
 your spectra or a          the agent writes a          checks, traces every          click-to-advance
 cited measured source      JSON spec                   value, renders                bilingual page
```

| 部件 Part | 文件 File | 负责什么 Job |
|---|---|---|
| Skill | `skills/nmr-step-walkthrough/SKILL.md` | 教助手怎么讲：一步一个推理动作、推理顺序、真实性底线。How to teach: one move per click, the order of reasoning, the real-data rule. |
| 数据格式 Spec | `SCHEMA.md` | JSON 描述里每个字段的含义。What every field of the spec means. |
| 峰表导入 Import | `lib/peaks.mjs` | 把文本峰表读成谱图数据，原文原样存为来源。Reads a text peak list; the text itself becomes the source. |
| 校验与核对 Validator | `lib/build.mjs` | 结构、**逐值溯源**、**化学自洽**、教学质量。Structure, **per-value provenance**, **chemical consistency**, teaching quality. |
| 播放器 Player | `lib/player.html` | 谱图、结构、四句讲解、归属表、来源角标。Spectra, structure, four beats, table, source marks. |
| 服务器 Server | `server.mjs` | MCP（stdio / HTTP）和命令行 `--parse`、`--audit`、`--build`。MCP over stdio or HTTP, plus the CLI. |

## 完整流程 / The whole process

从拿到数据到交出页面，一共五步。每一步做什么、由谁把关：

| 步骤 Step | 做什么 What happens | 把关 Checked by |
|---|---|---|
| **1. 拿到数据** Get the data | 文本峰表 → `parse_nmr_peak_list` 直接读进来，原文原样成为来源，不手抄数字；谱图图片 → 读数，逐个写进来源的 `covers`；只给化合物名 → 找有出处的实测数据，找不到就停下来问你。Text → parsed, image → values quoted, name only → a cited measured source or a question back to you. | 解析器把读不懂的部分列在 `unparsed` 里，不猜。Anything unread is listed, never guessed. |
| **2. 记录来源** Record the source | 每个来源的 `covers` 写出它给的数；推算出来的数（比如由谱线位置算 J）连算式和误差一起写；只给范围的写成 `span`。Quote the numbers; derived values with their arithmetic; ranges stay ranges. | 第二关逐值核对。Gate 2. |
| **3. 写讲解** Write the steps | 一步一个推理动作，观察、依据、结论、核对四拍；推理顺序见 `STYLE-GUIDE.md`。One move per click, four beats. | 教学检查：每步有结论、每个峰都归属、最后一步给答案。Teaching checks. |
| **4. 校验并生成** Validate and build | `validate` 四层检查：结构、溯源、化学自洽、教学；`build` 只在没有错误时生成。Four layers; build refuses on any error. | 第二关、第三关。Gates 2 and 3. |
| **5. 交付** Hand over | 发布成 Artifact 或给出文件路径，并附上生成时给出的一句说明：数据来自哪里、多少项是 ≈ 或 *。Publish, and say where the data came from. | `build` 返回的 `handover` 句子，按统计数字生成，不靠记忆。Generated from the counts. |

## 真实性：三道关 / Real data: three gates

这是本项目的底线：**页面上每一个位移、J 值和相关峰，都必须能追溯到一份真实测得的数据**——你自己的谱图或峰表，或者注明出处的实测来源。凭记忆写出来的"差不多的数"不算数据。

The ground rule: **every shift, J value and cross peak on the page must trace back to measured data**, your own spectra or peak list or a cited measured source. A plausible number recalled from memory is not data. Three gates enforce it.

**第一关：Skill 规定怎么找数据 / Gate 1: the skill says how to get data.** 先找来源再动笔；在 `sources[].covers` 里**原样写出**来源给的数；来源不给的值打上标记；来源里没有的谱不画；来源有错就写明，不悄悄改。找不到数据就停下来问你。

**第二关：校验器逐值核对 / Gate 2: the validator checks every value.** `validate` 和 `build` 会把每个数和来源对一遍：

| 检查 Check | 结果 Result |
|---|---|
| 没有 `sources` | 错误，拒绝生成（除非你明确接受 `unverified: true`，页面会挂红色"数据未核对"） |
| 来源没有 `covers` | 错误 |
| 某张 2D 谱（COSY、HSQC、NOESY……）没有任何来源提到这个实验，却画了实测峰 | 错误：不画来源里没有的谱 |
| 某个位移或 J 显示为实测，但没有任何来源的 `covers` 里有这个数 | 警告：在 `covers` 里写出它、用 `src` 指明来源，或者标 `est` / `Jest` |
| 同一张谱里两个峰用了同一个数 | 警告：很可能其中一个不是实测 |
| 讲解文字把标了 ≈ 的值说成实测（同一句里没有 ≈、约、典型值之类的字样） | 警告：正文和表格必须一致 |
| 谱图的 `mhz` 和来源写的场强对不上（¹³C 按 ¹H 频率 × 0.2515 换算也算对上） | 警告：峰形按这个频率画，必须用实测的 |

"对得上"按精度算：来源写 6.978，页面写 6.98，算对上；页面写 6.99 就对不上。数字要独立成词，`C6` 里的 6 不算 J = 6 Hz。`npm test` 里有一个突变测试：把示例里每个实测位移改一点点，校验器能抓到 98% 左右；漏掉的是改动后恰好等于来源里另一个真实数字的情况。

数对了，拼起来也可能错。所以校验器还会把各部分互相对一遍：

| 化学自洽检查 Consistency check | 结果 Result |
|---|---|
| 画出来的结构和分子式对不上（按标签和价键数 C、H、N、O……） | 警告：答案和分子式矛盾 |
| 某个原子的 H 数加键级不符合它的价态（比如 CH 上画了两个双键） | 警告：检查键级 |
| ¹H 积分加起来超过分子式的 H 数 | 警告 |
| ¹³C 信号数（溶剂峰除外）超过分子式的 C 数 | 警告 |
| 2D 交叉峰落在任何 1D 峰之外（¹H ±0.03，¹³C ±0.6 ppm） | 警告：2D 峰必须落在 1D 信号上 |

用同样的突变法试过：把示例里每根键的键级改掉、删掉任意一个原子，100% 被抓到（70/70、70/70）；把 2D 峰挪 0.31 ppm，84/91 被抓到，漏掉的是挪到了另一个真实的峰上。

The same mutation approach on the consistency checks: every flipped bond order and every deleted atom in the examples is caught (70/70 each); 84 of 91 cross peaks moved by 0.31 ppm are caught, the rest landing on another real peak.

**这道关是必要条件，不是充分条件。** 它证明"这个数在来源里出现过"，不能证明归属一定对。归属对不对，靠讲解本身的推理和你的核对。

Matching respects precision (a source's 6.978 matches the page's 6.98, not 6.99) and whole numbers only (the 6 in `C6` is not a J of 6 Hz). A mutation test in `npm test` nudges every measured shift in the examples; the validator flags about 98% of them, missing only nudges that land exactly on another real number in the source. **This gate is necessary, not sufficient**: it proves a number appears in the source, not that the assignment is right.

**第三关：页面上看得见 / Gate 3: the page shows it.**

| 页面上的标记 Mark | 意思 Meaning |
|---|---|
| 右上角绿色徽章 `✓ 实测数据 · N 个来源` | 点开直接跳到归属表和来源 / opens the table and sources |
| 红色徽章 `⚠ 数据未核对` | 没有来源，按 `unverified` 生成 / built without sources |
| 数字右上角的小号 `¹` `²` | 这个数是在第几个来源里找到的 / which numbered source the value was found in |
| `≈` | 文献典型值，不是所引谱图的读数 / typical literature value |
| `7.46–6.83` 和一个没有细节的宽峰 | 来源只报告了范围，照原样写，不编中点 / the source gives only a range; no midpoint is invented |
| 2D 图里灰色虚线圈和 `*` | 按结构预期的峰，来源没有列出 / expected from the structure, not listed |
| 归属表底部的"逐值核对" | 多少项有出处、多少项 ≈、多少项 * / counts of sourced, ≈ and * values |

谱线形状是程序按峰表画的示意图（洛伦兹线形加一级裂分）：位移是真的，峰形不是原始谱图，页面上也这么写。

Line shapes are schematic, computed from the peak list (Lorentzian lines, first-order splitting): the shifts are real, the shapes are not the raw spectra, and the page says so.

想看一份描述的完整溯源清单 / To list every value and its source:

```bash
node server.mjs --audit examples/pulegone.json
```

## 长什么样 / What it looks like

走一遍：从提问到答案，每一步都是一次点击。图都是缩略图，点开看大图。/ A walk from question to answer, one click per step. Images are thumbnails; click to enlarge.

**1. 关键步骤先提问 / Key steps ask first** — 先给问题，自己想一想再点开答案。/ the question comes first, you predict before the next click reveals the rest.

<img src="docs/media/ask-first.png" width="360" alt="先提问 / ask first">

**2. 放大拥挤区域，四句讲解 / Zoom in, four beats** — 谱图放大到当前信号，旁边是观察、依据、结论、核对四句。/ the spectrum zooms to one signal with the Observe / Rule / So / Check card beside it.

<img src="docs/media/step-1h-aromatic.png" width="360" alt="1H 放大 / 1H zoom">

**3. 2D 谱带投影 / 2D maps with projections** — COSY、HSQC/HMQC、HMBC 带 1D 投影，高亮当前相关峰。/ 2D maps carry 1D projections and highlight the active cross peak.

<img src="docs/media/step-hmqc.png" width="360" alt="HMQC">

**4. 结构一块块长出来 / The structure grows** — 没推出来的原子和键不画，箭头标出相关。/ nothing is drawn before it is deduced; arrows mark the correlation.

<img src="docs/media/step-hmbc-oh.png" width="360" alt="HMBC">

**5. 最后核对并给出答案 / Final check and answer** — 数原子、对 DBE、每个峰都归属，再给化合物名。/ count atoms, check DBE, every peak assigned, then name the compound.

<img src="docs/media/final-answer.png" width="360" alt="答案 / final answer">

**6. 每个数都标出处 / Every value carries its source** — 右上角徽章点开就是归属表；每个位移右上角的小号数字是来源编号，底部有逐值核对的统计，并逐项说明每个来源给了什么、没给什么。/ the badge opens the table; each shift carries the number of the source it was found in, and the footer counts sourced, ≈ and * values and says what each source does and does not provide.

<img src="docs/media/sources.png" width="360" alt="来源 / sources">

**7. 三种语言，深浅两色 / Three text modes, dark and light** — 中文、English、双语任选，朗读每次一种语言。/ 中文 / English / bilingual, read aloud one language at a time.

<img src="docs/media/light-english.png" width="360" alt="English 浅色 / English light">

功能 / Features

- 一屏完成学习，按平板横屏设计，手机上自动改成上下排列。
- 文字可选中文、English 或双语。朗读每次一种语言，用设备自带的系统语音。
- 1D 谱（¹H、¹³C 等）和 2D 谱（COSY、HSQC/HMQC、HMBC、TOCSY、NOESY）。
- 归属表随步骤逐行填上，另有全文讲稿。
- 生成的是一个不依赖网络的 HTML 文件，可以直接打开，也可以发布成 Claude Artifact。

## 安装 / Install

需要 Node.js 18 或更高版本，没有其他依赖。先把仓库克隆到一个固定位置：

```bash
git clone https://github.com/FelixJiashengFu/nmr-walkthrough.git
cd nmr-walkthrough
npm test   # 可选：自检
```

然后按你用的工具运行 `node scripts/install.mjs <工具名>`。脚本会把 Skill 复制到该工具的用户级技能目录，并把 MCP 服务器写进它的配置文件（保留已有的其他服务器）。只能在界面里添加的工具，脚本会打印出要粘贴的内容。加 `--dry-run` 可以只看不改。

也可以不克隆：到 [Releases](https://github.com/FelixJiashengFu/nmr-walkthrough/releases) 下载 `nmr-walkthrough.mcpb`（Claude Desktop 双击安装）或 `nmr-step-walkthrough-skill.zip`（自带生成器的技能文件夹，适合只能上传技能的工具）。

### 国内平台 / Chinese platforms

| 工具 Tool | 命令 Command | Skill 位置 | MCP 配置 |
|---|---|---|---|
| 豆包工作 Doubao Work | `doubao`（打印步骤） | 界面上传 `standalone-skill/` | 界面新建自定义连接器（HTTP） |
| Qoder（阿里） | `qoder` | `~/.qoder/skills/` | `~/.qoder/settings.json` |
| 通义灵码 Lingma | `lingma` | `~/.lingma/skills/` | 界面：个人设置 → MCP 服务 → 手工添加 |
| Qwen Code | `qwen` | `~/.qwen/skills/` | `~/.qwen/settings.json` |
| WorkBuddy（腾讯） | `workbuddy` | `~/.workbuddy/skills/` | `~/.workbuddy/mcp.json` |
| CodeBuddy（腾讯） | `codebuddy` | `~/.codebuddy/skills/` | `~/.codebuddy/mcp.json` |
| Trae（字节） | `trae`（打印步骤） | `~/.agents/skills/` | 界面：设置 → MCP → 手动添加，或项目里的 `.trae/mcp.json` |
| 文心快码 Comate（百度） | `comate` | `~/.comate/skills/` | `~/.comate/mcp.json` |
| Kimi Code CLI（月之暗面） | `kimi` | `~/.kimi-code/skills/` | `~/.kimi-code/mcp.json` |
| DeepSeek Harness | 插件，见下方 | 插件自带 | 插件自带 |
| Cherry Studio | `cherry`（打印步骤） | 不安装 | 界面里添加 STDIO 服务器 |

### 其他平台 / Other platforms

| 工具 Tool | 命令 Command | Skill 位置 | MCP 配置 |
|---|---|---|---|
| Claude Code | 插件，见下方 | 插件自带 | 插件自带 |
| Claude Desktop | 下载 `.mcpb` 双击 | 不需要 | 扩展自带 |
| Codex | `codex` | `~/.agents/skills/` | `~/.codex/config.toml` |
| Gemini CLI | `gemini extensions install https://github.com/FelixJiashengFu/nmr-walkthrough` | 扩展自带 | 扩展自带 |
| Antigravity | `antigravity` | `~/.gemini/config/skills/` | `~/.gemini/config/mcp_config.json` |
| Cursor | `cursor` | `~/.cursor/skills/` | `~/.cursor/mcp.json` |
| VS Code Copilot | `vscode` | `~/.copilot/skills/` | `~/.copilot/mcp-config.json` |
| Windsurf | `windsurf` | `~/.agents/skills/` | `~/.codeium/windsurf/mcp_config.json` |
| Kiro | `kiro` | `~/.kiro/skills/` | `~/.kiro/settings/mcp.json` |
| Cline | `cline` | `~/.cline/skills/` | `~/.cline/data/settings/cline_mcp_settings.json` |
| Zed | `zed`（打印步骤） | `~/.agents/skills/` | 设置文件里的 `context_servers` |
| opencode | `opencode`（打印命令） | `~/.config/opencode/skills/` | `opencode mcp add` |
| 只要 Skill | `agents` | `~/.agents/skills/` | 无 |

所有写 JSON 的工具用的都是同一种写法，只是文件位置不同：

```json
{
  "mcpServers": {
    "nmr-walkthrough": { "command": "node", "args": ["/绝对路径/nmr-walkthrough/server.mjs"] }
  }
}
```

### Claude Code

```bash
claude plugin marketplace add FelixJiashengFu/nmr-walkthrough
claude plugin install nmr-walkthrough@nmr-walkthrough
```

插件同时带上 MCP 服务器和 Skill。不想用插件的话：`node scripts/install.mjs claude`，再按提示运行 `claude mcp add nmr-walkthrough --scope user -- node /绝对路径/server.mjs`。

### Codex

`node scripts/install.mjs codex`，或者手动在 `~/.codex/config.toml` 里加：

```toml
[mcp_servers.nmr-walkthrough]
command = "node"
args = ["/绝对路径/nmr-walkthrough/server.mjs"]
```

并把 `skills/nmr-step-walkthrough` 复制到 `~/.agents/skills/`（或项目里的 `.agents/skills/`）。

### Gemini CLI 和 Qwen Code 扩展

仓库根目录的 `gemini-extension.json` 让它可以作为扩展安装，一次带上 MCP 服务器和 Skill：

```bash
gemini extensions install https://github.com/FelixJiashengFu/nmr-walkthrough
qwen extensions install https://github.com/FelixJiashengFu/nmr-walkthrough   # Qwen Code 文档说会把 Gemini 扩展自动转换
```

### Antigravity

`node scripts/install.mjs antigravity` 一次装好三样东西：把 Skill 复制到 `~/.gemini/config/skills/`、把 MCP 服务器写进 `~/.gemini/config/mcp_config.json`、把全局规则 `ANTIGRAVITY.md` 复制到 `~/.gemini/rules/nmr-walkthrough.md`（相当于别的工具里的 `GEMINI.md`，让助手在遇到 NMR 题时自动用这个技能）。

也可以手动配置。MCP 服务器（全局 `~/.gemini/config/mcp_config.json`，或项目里的 `.agents/mcp_config.json`）：

```json
{
  "mcpServers": {
    "nmr-walkthrough": { "command": "node", "args": ["/绝对路径/nmr-walkthrough/server.mjs"] }
  }
}
```

或在智能体面板里粘贴：⋮ → MCP Servers → Manage MCP Servers → View raw config。规则文件放全局 `~/.gemini/rules/` 或项目里的 `.agents/rules/`，Skill 放 `~/.gemini/config/skills/` 或 `.agents/skills/`。配好后在 CLI 里用 `/mcp` 可以查看服务器状态。

### 各工具的补充说明

- Antigravity：安装方式见上面的 [Antigravity 小节](#antigravity)。规则文件 `ANTIGRAVITY.md` 全局放 `~/.gemini/rules/`、项目级放 `.agents/rules/`；项目级 MCP 和 Skill 位置是 `.agents/mcp_config.json` 和 `.agents/skills/`。
- Qoder：命令行也可以用 `qodercli mcp add nmr-walkthrough -s user -- node /绝对路径/server.mjs`。项目级位置是 `.mcp.json` 和 `.qoder/skills/`。
- WorkBuddy：也可以在"插件 → MCP 服务器 → 配置 MCP"里粘贴。Skill 也可以把 `SKILL.md` 拖进对话导入。
- CodeBuddy：项目级位置是项目里的 `.mcp.json` 和 `.codebuddy/skills/`。
- 文心快码：如果没有自动出现，在右上角"···"→ MCP →"手动配置"里粘贴。项目级位置是 `.comate/mcp.json` 和 `.comate/skills/`。
- Kimi Code CLI：设置了 `KIMI_CODE_HOME` 时以它为准。在 `kimi` 里运行 `/mcp-config` 可以检查服务器。项目级位置是 `.kimi-code/mcp.json` 和 `.kimi-code/skills/`。旧版 Kimi CLI 已归档，请用 Kimi Code。
- Trae：界面提示"命令中不能包含空格"，所以请把仓库放在没有空格的路径下。
- iFlow CLI 已于 2026 年 4 月停止服务，所以没有适配。

### DeepSeek Harness（DSH）

在 DSH 里打开"插件 → 添加插件"，填 `FelixJiashengFu/nmr-walkthrough` 或克隆下来的本地目录。命令行方式（先完全退出 DSH 桌面版）：

```bash
dsh plugin --profile desktop add github:FelixJiashengFu/nmr-walkthrough
```

`dsh/index.js` 是一个很小的宿主插件，用 DSH 自带的 MCP 客户端启动 `server.mjs`，并加载 `skills/` 里的 Skill。

### 豆包工作（Doubao Work）

豆包工作在自己的界面里添加技能和连接器，不读配置文件。分两步，第一步就够用。

**1. 上传技能（必做）。** 打开豆包电脑版，进入"技能 · 连接器 · 伙伴"，在"我的技能"里点右上角"新建 → 上传技能"，把仓库里的这个文件夹拖进去（或者用 Releases 里的 `nmr-step-walkthrough-skill.zip` 解压出来的文件夹）：

```
standalone-skill/nmr-step-walkthrough
```

这个文件夹是自带生成器的完整版技能（`SKILL.md` 加 `builder/`），不依赖连接器。之后在任务里说"用 nmr-step-walkthrough 讲这道题"，并附上你的谱图或峰表即可。

**2. 添加连接器（可选）。** 想让豆包通过 MCP 调用生成器，先用 HTTP 方式启动服务并保持运行：

```bash
node server.mjs --http 8765
```

然后在同一页面点"新建 → 新建自定义连接器"，传输类型选 HTTP，服务器 URL 填 `http://127.0.0.1:8765/mcp`。如果豆包工作连不上本机地址，就需要把服务部署到公网 HTTPS 地址，并设置环境变量 `NMR_MCP_TOKEN`，在连接器的自定义 Headers 里填 `Authorization: Bearer <你的令牌>`。

### 适配情况说明 / Compatibility notes

- MCP 服务器支持 stdio 和 HTTP（Streamable HTTP，`/mcp`）两种方式，自检和协议握手已在本仓库测试（`npm test`）。安装脚本对每种工具写出的文件也已测试。
- 各工具的配置路径取自它们的官方文档。以下几处官方文档没写清楚，用的是社区文章或通用位置：WorkBuddy 的 Skill 目录；Windsurf、Trae 没有写明 Skill 目录，所以放在通用的 `~/.agents/skills/`；文心快码只写了 MCP 文件位置和"手动配置"入口，JSON 写法按通用格式；Cherry Studio 的 MCP 帮助页写这份说明时打不开，只给出通用步骤。
- Qwen Code 的扩展转换、CodeBuddy 兼容 Claude Code 插件，都来自它们的文档描述，还没有实机验证。
- DeepSeek Harness 的插件按现有 DSH 0.2.x 插件的结构编写，还没有在真实的 DSH 里运行验证。DSH 仍是开发者预览版，接口可能变化。
- 豆包工作的官方帮助中心是动态页面，写这份说明时读不到正文。上面的菜单名称和步骤取自第三方教程；它是否支持本机命令方式（stdio）的连接器、能否访问 `127.0.0.1`、上传的技能里的脚本在本机还是云端运行，都没有查到官方说法，所以把自带生成器的技能作为主要方式。
- 这些工具里的实际加载效果还没有逐个实机测试。遇到问题请提 issue。

## 使用 / Use

装好后直接对助手说，例如：

> 用 nmr-step-walkthrough 讲一下这道题。这是我的 ¹H、¹³C、HSQC、HMBC 峰表：……

助手会先调用 `nmr_walkthrough_guide` 读讲解方法；你给的是文本峰表的话，用 `parse_nmr_peak_list` 直接读进来；然后写出 JSON 描述，用 `validate_nmr_walkthrough` 校验，再用 `build_nmr_walkthrough` 生成网页，交付时附上数据来源说明。**请把你自己的谱图或峰表给它。** 如果只给化合物名字，它必须先找到有出处的实测数据，找不到就应该停下来问你，而不是编数字。

| MCP 工具 | 作用 |
|---|---|
| `nmr_walkthrough_guide` | 返回讲解方法、数据格式和一个完整示例 |
| `parse_nmr_peak_list` | 把文本峰表（中英文标点都行）读成谱图数据，原文原样作为来源；读不懂的部分单独列出 |
| `validate_nmr_walkthrough` | 检查描述：缺来源、来源没写 `covers`、找不到出处的数值、来源里没有的谱、结构和分子式不符、价态不对、2D 峰不在 1D 峰上、未归属的峰、没有结论的步骤；并返回溯源清单 |
| `build_nmr_walkthrough` | 生成一个自包含的 HTML 页面，并返回溯源统计和一句交付说明 |

不用 MCP 也可以直接用命令行：

```bash
node server.mjs --parse peaks.txt --label "我的峰表" > part.json                 # 文本峰表 → 谱图数据和来源
node server.mjs --build examples/vanillin.json vanillin.html --standalone   # 校验并生成，打印交付说明
node server.mjs --audit examples/vanillin.json                              # 逐值列出出处，有找不到出处的值就以非零状态退出
```

## 示例 / Examples

| 示例 Example | 难度 Level | 分子式 | 用到的谱 Spectra | 来源 Source | 看点 What it teaches |
|---|---|---|---|---|---|
| `ethyl-crotonate.json` | 入门 | C₆H₁₀O₂ | ¹H ¹³C COSY HSQC HMBC | Utah 500 MHz 报告 + Magritek 60 MHz | 由 J 读出 E 式双键，COSY 走一遍，HMBC 接上酯基 |
| `estragole.json` | 入门 | C₁₀H₁₂O | ¹H ¹³C COSY HMQC | Utah 800 MHz 报告 | 10 个碳只有 8 个峰 → 对二取代；烯丙基耦合网；来源没有 HMBC，最后一步说明少了它缺什么 |
| `ibuprofen.json` | 中等 | C₁₃H₁₈O₂ | ¹H ¹³C COSY HSQC-ME HMBC | Oxford Instruments 60 MHz 台式谱 | 实测 J 搭出异丁基，对称性定对位，HSQC-ME 拆开偶然重叠 |
| `vanillin.json` | 进阶 | C₈H₈O₃ | ¹H ¹³C HMQC HMBC | Utah 500 MHz + UNC Pembroke 交叉核对 | 溶剂峰混在芳香区，HMQC 拆重叠，HMBC 定三个取代基 |
| `pulegone.json` | 中等 | C₁₀H₁₆O | ¹H ¹³C DEPT HSQC HMBC | BMRB bmse000839，500 MHz | 积分只有 15 H，HSQC 找出藏起来的 H；J 由谱线位置换算，算式写在来源说明里 |
| `melatonin.json` | 进阶 | C₁₃H₁₆N₂O₂ | ¹H ¹³C COSY HMQC HMBC | Utah 500 MHz 报告 | N–H 交换少两个 H；HMBC 搭侧链，COSY + HMBC 定吲哚取代 |

每个示例的 `sources[].covers` 原样写出来源给的数，`node server.mjs --audit` 能逐项对上；来源没有给出的值都标了 ≈ 或 *。有几份来源是大学的学生实验报告，本身有笔误或缺项（例如巴豆酸乙酯报告把 C-3 误印成溶剂峰位置，褪黑素报告没写溶剂），示例里都写明了，没有悄悄改。

Each example's `sources[].covers` quotes the numbers its source gives, so `--audit` traces every value; anything the source lacks carries ≈ or *. Some sources are student lab reports with typos or gaps (the ethyl crotonate report misprints C-3 at the solvent position; the melatonin report omits the solvent): the examples say so rather than silently correcting them.

## 文件 / Files

- `server.mjs` MCP 服务器和命令行
- `lib/player.html` 播放器模板，`lib/build.mjs` 校验、溯源、化学自洽检查与生成，`lib/peaks.mjs` 文本峰表解析
- `skills/nmr-step-walkthrough/SKILL.md` Skill
- `STYLE-GUIDE.md` 讲解方法，`SCHEMA.md` 数据格式
- `standalone-skill/` 自带生成器的完整版技能（由 `scripts/pack-skill.mjs` 生成，给只能上传技能文件夹的工具用）
- `scripts/install.mjs` 各工具的安装脚本，`scripts/test.mjs` 自检
- `.claude-plugin/`、`.mcp.json` Claude Code 插件；`dsh/`、`cordis.patch.yml` DeepSeek Harness 插件
- `gemini-extension.json`、`GEMINI.md` Gemini CLI / Qwen Code 扩展；`ANTIGRAVITY.md` Antigravity 规则文件；`manifest.json` Claude Desktop 扩展（由 `scripts/pack-mcpb.mjs` 打包）；`server.json` MCP Registry 登记信息
- `.github/workflows/` 自动测试和发布（推送 `v*` 标签时生成 Release）

## 致谢 / Credits

讲解的写法学自 [nmr.tips](https://nmr.tips) 的解答方式：一次只讲一个推理动作，先观察再下结论。本项目只借鉴方法，没有使用该网站的题目、文字或图片。

License: MIT
