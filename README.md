# NMR Walkthrough · 核磁共振分步解谱

从分子式出发，跟着谱图一步步判断结构。每一步高亮相关信号，更新结构和归属表。点击归属表中的编号，可以查看引用的原始记录与核对范围。

Build a bilingual NMR lesson from a peak list, a proposed structure and a sequence of reasoning steps. The CLI and MCP server generate **one offline HTML file**. The author supplies the assignments.

[快速上手](#quick-start) · [示例](#examples) · [数据核对](#evidence) · [安装](#install) · [JSON 格式](SCHEMA.md) · [讲解方法](STYLE-GUIDE.md) · [测试](#tests)

<a href="https://github.com/FelixJiashengFu/nmr-walkthrough#start-of-content" title="打开仓库后，点击右上角的 Star"><img src=".github/star-zh.svg" width="182" height="36" alt="在 GitHub 点星 · nmr-walkthrough"></a>

![香草醛的 HMBC 讲解。高亮的三个交叉峰对应右侧结构上的羟基与邻碳。](docs/media/step-hmbc-oh.png)

<a id="quick-start"></a>
## 快速上手 / Quick start

安装 Node.js 18 或更新版本即可。先用仓库里的香草醛示例生成一个离线页面。

```bash
git clone https://github.com/FelixJiashengFu/nmr-walkthrough.git
cd nmr-walkthrough
node server.mjs --build examples/vanillin.json vanillin.html --standalone --strict
```

在浏览器打开 **vanillin.html**。点击谱图或按 → 推进，遇到问题先猜再点“看答案”。按 ← 返回，按 Esc 关闭资料页。点击谱图上方的实验名可查看全谱。选择“归属表”查看每个峰的位移、J 值与来源。

Open **vanillin.html** in a browser. Click the plot or use ← and → to navigate. Select a spectrum for its full range, **Table** for assignments or **Sources** for evidence. Esc returns to the lesson. Reading aloud uses the voices available on the device.

<details>
<summary>查看提问、局部放大、英文讲解和来源页 / More screenshots</summary>

<img src="docs/media/ask-first.png" width="430" alt="先回答问题 / Predict first">
<img src="docs/media/step-1h-aromatic.png" width="430" alt="放大芳香区 / Aromatic region">
<img src="docs/media/step-hmqc.png" width="430" alt="HMQC 分开重叠峰 / Resolving overlap">
<img src="docs/media/light-english.png" width="430" alt="English explanation">
<img src="docs/media/sources.png" width="430" alt="逐项核对 / Evidence">
<img src="docs/media/final-answer.png" width="430" alt="结构与最终归属 / Final structure">

</details>

<a id="examples"></a>
## 示例 / Examples

| 示例 Example | 难度 Level | 分子式 | 用到的谱 Spectra | 来源 Source | 看点 What it teaches |
|---|---|---|---|---|---|
| [ethyl-crotonate.json](examples/ethyl-crotonate.json) | 入门 | C₆H₁₀O₂ | ¹H ¹³C COSY HSQC HMBC | [Utah](https://www.chemistry.utah.edu/nmr_assignment_of_ethyltranscrotonate/) + [Magritek](https://magritek.com/wp-content/uploads/2020/06/Case-Study-Spinsolve-Ethylcrotonate.pdf) | 区分绘图 J 和实测 J，用 COSY 和 HMBC 拼出酯的骨架 |
| [estragole.json](examples/estragole.json) | 入门 | C₁₀H₁₂O | ¹H ¹³C COSY HMQC | [Utah 800 MHz](https://www.chemistry.utah.edu/nmr_assignment_of_4allylanisole/) | 10 个碳只有 8 个峰 → 对二取代；烯丙基耦合网；来源没有 HMBC，最后一步说明少了它缺什么 |
| [ibuprofen.json](examples/ibuprofen.json) | 中等 | C₁₃H₁₈O₂ | ¹H ¹³C COSY HSQC-ME HMBC | [Oxford Instruments 60 MHz](https://nmr.oxinst.com/assets/uploads/MagRes/App%20Notes/X-Pulse/App-Note-Structural-Elucidation-by-Benchtop-NMR-Spectroscopy-Ibuprofen.pdf) | 实测 J 搭出异丁基，对称性定对位，HSQC-ME 拆开偶然重叠 |
| [vanillin.json](examples/vanillin.json) | 进阶 | C₈H₈O₃ | ¹H ¹³C HMQC HMBC | [Utah 500 MHz 海报](https://www.chemistry.utah.edu/nmr_assignment_of_vanillin/) | 溶剂峰混在芳香区，HMQC 拆重叠，HMBC 定三个取代基 |
| [pulegone.json](examples/pulegone.json) | 中等 | C₁₀H₁₆O | ¹H ¹³C DEPT HSQC HMBC | [BMRB bmse000839](https://bmrb.io/metabolomics/mol_summary/show_data.php?id=bmse000839) | 积分只有 15 H，HSQC 找出藏起来的 H；J 由谱线位置换算，算式写在来源说明里 |
| [melatonin.json](examples/melatonin.json) | 进阶 | C₁₃H₁₆N₂O₂ | ¹H ¹³C COSY HMQC HMBC | [Utah 500 MHz](https://www.chemistry.utah.edu/nmr_assignment_of_melatonin/) | N–H 交换少两个 H；HMBC 搭侧链，COSY + HMBC 定吲哚取代 |
| [4-fluorobenzoic-acid.json](examples/4-fluorobenzoic-acid.json) | 中等 | C₇H₅FO₂ | ¹H ¹³C{¹H} ¹⁹F | [Xu et al., *Molecules* 2023](https://doi.org/10.3390/molecules28073031) | 零 2D 仅凭对称性、负区 ¹⁹F 位移与完整 ¹J/²J/³J/⁴J_CF 偶合阶梯（249.0 / 21.9 / 9.4 / 2.8 Hz）定对位结构，内置 4-F / 3-F / 2-F DP4+ 对比 |

<a id="evidence"></a>
## 数据能核对到哪一步？ / What the audit checks

**谱线由峰表绘制，是示意图。** 每个来源的 `covers` 应抄录读数、单位、实验与必要的计算过程。程序离线检查这些记录。作者仍需核对原谱、积分、峰形、溶剂、连接方式与立体化学。

The audit uses the text and coordinate pairs supplied in the JSON. It cannot authenticate a publication or decide whether an assignment is correct. Check the original spectra before drawing conclusions.

| 清单 / CLI | 页面与核对范围 / Evidence |
|---|---|
| `num` | 位移或 J 与引文数字匹配，频率须带 MHz。Numeric match in the supplied record. |
| `pair` | 同一实验的两个坐标在 `correlations` 中成对出现。A listed 2D pair matches. |
| `map` | 只核对到实验，交叉峰需要逐个看原谱。Experiment-level evidence only. |
| `src` | 作者用 `src` 指定了来源，未匹配到原数。Manual attribution only. |
| `calc` | 由仪器频率换算的核频率。Inferred frequency. |
| `≈` / `*` | 估计的位移或 J / 预期的二维峰。Estimated value / predicted cross peak. |
| `??` | 未匹配，页面会提示，`--audit` 返回非零状态。Unmatched entry. |

例如，[胡薄荷酮](examples/pulegone.json) 的 18 对坐标来自 BMRB 的 [NMR-STAR 峰表](https://bmrb.io/ftp/pub/bmrb/metabolomics/entry_directories/bmse000839/bmse000839.str)。[巴豆酸乙酯](examples/ethyl-crotonate.json) 的 J 值用于示意裂分，E 构型沿用原报告的样品标注。两个示例能支持的推断不同。

```bash
node server.mjs --audit examples/pulegone.json --strict
node server.mjs --audit examples/ethyl-crotonate.json
```

`--strict` 会将所有警告作为错误处理。仅有实验名、手动指定来源、明确标记的估计值和预期峰会分别列出，仍需人工判断。详细规则见 [SCHEMA.md](SCHEMA.md)。

Strict mode fails on all warnings. Entries marked `map`, `src`, `≈` or `*` remain visible for separate review even when strict mode passes.

## 使用自己的峰表 / Use your own data

1. 用 `node server.mjs --parse peaks.txt --label "我的峰表" > part.json` 导入文本。对照终端里的 `unparsed` 补查缺项。
2. `part.json` 只含来源与谱图。参照 [vanillin.json](examples/vanillin.json) 补充结构、双语步骤和归属，保存为 `lesson.json`。
3. 运行 `node server.mjs --audit lesson.json`。查清警告后，用 `node server.mjs --build lesson.json lesson.html --standalone --strict` 生成页面。

The parser produces a partial spec. Review unread fragments, then add the teaching steps and molecular drawing before building. The [schema](SCHEMA.md) documents field names and the [teaching guide](STYLE-GUIDE.md) explains how to separate observations from inferences.

### 用助手生成 / MCP tools

> 用 nmr-step-walkthrough 讲这道题。请标明每个数据的出处，把无法确定的归属留作待核实项。下面是我的峰表……

| 工具 / Tool | 用途 / Use |
|---|---|
| `nmr_walkthrough_guide` | 阅读方法、格式与完整示例 / Read the schema and worked example |
| `parse_nmr_peak_list` | 导入原文峰表，附 Gottlieb/Fulmer 溶剂杂质提示与 SHA-256 指纹 / Import text with solvent hints & SHA-256 |
| `import_nmr_file` | 直读 Bruker TopSpin (`1r`/`fid`/`acqus`/`procs`/XML)、Varian (`fid`/`procpar`)、JEOL (`.jdf`)、NMRium (`.nmrium`)、NMR-STAR、NMReDATA、JCAMP-DX、Mnova CSV / Import vendor binaries & standard NMR formats |
| `fetch_nmr_reference` | 直连 BMRB API v2、nmrXiv、NMRShiftDB2、NP-MRD、PubChem 拉取带来源与摘要指纹的实测数据 / Fetch live sourced data from open NMR & chemical DBs |
| `layout_molecule` | SMILES / Molfile 自动生成 2D 坐标、立体键、避让编号 `numAt` 与 1-WL 对称轨道 / Auto 2D layout & symmetry |
| `analyze_nmr_signals` | 18 项物理有机、信号处理与立体化学工具：Hoye `J` 反演、Fulmer 溶剂检测、Karplus、位移增量、HRMS、二级量子模拟、CASE/LSD、FID FFT/ACME/ALS、GSD 拟沃格特分峰、McConnell–Bloch DNMR、HOSE 预测、DP4+、模糊 4J HMBC、NOE/立体化学、DOSY 聚类、多核偶合查询 |
| `verify_nmr_structure` | 一键 Mnova-Verify / ACD-Spectrus 风格结构核验：经验 HOSE ¹³C/¹H 预测、Δδ 热力图与 MAE/RMSD/R²、DP4+ 候选排序、模糊 HMBC 与 NOE 立体化学检查（均显式标注 `predicted`/`derived`） |
| `validate_nmr_walkthrough` | 核对引用、FID 溯源红线、图论键程 (HSQC/COSY/HMBC/H2BC/ADEQUATE/INADEQUATE)、DEPT 一致性、价态、分子式、投影与结构化自愈诊断 / Full graph + provenance audit |
| `build_nmr_walkthrough` | 生成单文件离线 v3.0 Pro HTML：分子↔谱图↔表格双向高亮同步、Δδ 热力图、J-偶合弧、交互积分定标、2D 等高线/十字切片、侦探盲测模式、5 标签离线 NMR Lab（FID/GSD/DNMR/Verify+DP4+/Stereo+多核+DOSY）与期刊实验一键复制栏 |
| `export_nmr_publication` | 导出 ACS / RSC / Angewandte / Markdown / LaTeX / HTML 期刊实验文本（透明保留 `≈` 标注）、NMRium v4 (`.nmrium`)、零剧透盲测学生考题包（含 SHA-256 答案核验哈希）、NMReDATA、Anki、Marp、LaTeX 讲义或 Web Component |

### v3.0 Pro Suite 命令行能力 / v3.0 CLI commands

```bash
node server.mjs --fetch pubchem vanillin                             # 拉取 PubChem / NP-MRD / BMRB / nmrXiv / NMRShiftDB2
node server.mjs --import spectrum.jdf                                # 直读 JEOL .jdf / Bruker 目录或 1r+fid / Varian / NMRium / NMReDATA / NMR-STAR / JCAMP-DX
node server.mjs --verify examples/4-fluorobenzoic-acid.json          # 经验 HOSE + Δδ + DP4+ + 模糊 HMBC 综合核验
node server.mjs --analyze multinucleus_info 19F --j 249.0 --ppm -106.9 # 多核化学位移与 J_CF/J_CP 偶合阶梯查询
node server.mjs --analyze hoye 1.009,0.997 --mhz 500                 # Hoye 递归多重峰 J 反演
node server.mjs --analyze hrms C6H5Br --adduct "[M+H]+"              # HRMS 精确质量与同位素簇
node server.mjs --analyze case examples/pulegone.json                # CASE 约束收敛进度与 LSD 脚本生成
node server.mjs --export acs examples/vanillin.json exp.txt          # 导出 ACS/RSC/Angewandte/LaTeX/HTML 实验段、NMRium v4、盲测 Quiz 包或 NMReDATA/Anki/Marp/WebComponent
node server.mjs --studio examples/4-fluorobenzoic-acid.json 8787     # 启动本地 NMR Studio Pro（拖拽导入二进制谱、真 --strict 审计、2D Δδ 热力图、FID/GSD 沙盒）
```

<a id="install"></a>
## 安装 / Install

生成网页只需要 Node.js 18+。按上方步骤克隆仓库后，选择下面的平台并运行 `node scripts/install.mjs <工具名>`。脚本会把 Skill 复制到该工具的用户级技能目录，并把 MCP 服务器写进它的配置文件（保留已有的其他服务器）。只能在界面里添加的工具，脚本会打印出要粘贴的内容。加 `--dry-run` 可以只看不改。

如需已经发布的版本，可到 [Releases](https://github.com/FelixJiashengFu/nmr-walkthrough/releases) 下载 `nmr-walkthrough.mcpb`（Claude Desktop 双击安装）或 `nmr-step-walkthrough-skill.zip`（自带生成器的技能文件夹）。发布包可能比 main 分支旧。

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

HTTP 构建会直接返回 HTML，服务器不保存文件。请勿传入 `output_path`。指定非本机监听地址时，必须设置 `NMR_MCP_TOKEN`。浏览器跨域连接还需用 `NMR_MCP_ORIGIN` 指定允许的完整来源（协议、主机及端口）。

HTTP builds return HTML in memory. Omit `output_path`. Set `NMR_MCP_TOKEN` before listening beyond loopback. For a browser client on a different origin, set `NMR_MCP_ORIGIN` to its exact origin.

然后在同一页面点"新建 → 新建自定义连接器"，传输类型选 HTTP，服务器 URL 填 `http://127.0.0.1:8765/mcp`。如果豆包工作连不上本机地址，就需要把服务部署到公网 HTTPS 地址，并设置环境变量 `NMR_MCP_TOKEN`，在连接器的自定义 Headers 里填 `Authorization: Bearer <你的令牌>`。

### 适配情况说明 / Compatibility notes

- MCP 服务器支持 stdio 和 HTTP（Streamable HTTP，`/mcp`）两种方式，自检和协议握手已在本仓库测试（`npm test`）。安装脚本对每种工具写出的文件也已测试。
- 各工具的配置路径取自它们的官方文档。以下几处官方文档没写清楚，用的是社区文章或通用位置：WorkBuddy 的 Skill 目录；Windsurf、Trae 没有写明 Skill 目录，所以放在通用的 `~/.agents/skills/`；文心快码只写了 MCP 文件位置和"手动配置"入口，JSON 写法按通用格式；Cherry Studio 的 MCP 帮助页写这份说明时打不开，只给出通用步骤。
- Qwen Code 的扩展转换、CodeBuddy 兼容 Claude Code 插件，都来自它们的文档描述，还没有实机验证。
- DeepSeek Harness 的插件按现有 DSH 0.2.x 插件的结构编写，还没有在真实的 DSH 里运行验证。DSH 仍是开发者预览版，接口可能变化。
- 豆包工作的官方帮助中心是动态页面，写这份说明时读不到正文。上面的菜单名称和步骤取自第三方教程；它是否支持本机命令方式（stdio）的连接器、能否访问 `127.0.0.1`、上传的技能里的脚本在本机还是云端运行，都没有查到官方说法，所以把自带生成器的技能作为主要方式。
- 这些工具里的实际加载效果还没有逐个实机测试。遇到问题请提 issue。

<a id="tests"></a>
## 测试与维护 / Tests and maintenance

```bash
npm test
```

标准测试只用 Node.js，覆盖示例、错误输入、来源匹配、化学自洽、CLI、stdio、HTTP 和独立包一致性。修改构建器或示例后执行 `npm run pack:skill`，并一同提交 `standalone-skill/` 的更新。

Browser checks are separate. With `playwright-core` available and `CHROME_PATH` pointing to Chrome, run `npm run test:browser`. The [CI workflow](.github/workflows/test.yml) runs the Node tests on Linux and Windows and visits every step offline at four widths.

| 模块 / Module | 职责 / Responsibility |
|---|---|
| [server.mjs](server.mjs) | CLI, 10 MCP tools (stdio/HTTP) and Studio Pro HTTP API |
| [peaks](lib/peaks.mjs) · [validate](lib/validate.mjs) | Text import, v3 schema checks, FID provenance guards and references |
| [provenance](lib/provenance.mjs) · [chemistry](lib/chemistry.mjs) | Evidence matching, multi-nucleus Ξ ratios and graph-theoretic chemistry checks |
| [dsp](lib/dsp.mjs) · [predictor](lib/predictor.mjs) · [stereo](lib/stereo.mjs) | Offline browser-safe FFT/ACME/ALS/GSD/DNMR, HOSE/Δδ/DP4+/fuzzy-HMBC, NOE/Karplus/multi-nucleus/DOSY engines |
| [importers](lib/importers.mjs) · [binary-importers](lib/binary-importers.mjs) · [exporters](lib/exporters.mjs) · [journal-exporters](lib/journal-exporters.mjs) | Bruker/Varian/JEOL/NMRium/NMR-STAR/NMReDATA/JCAMP importers, NP-MRD/PubChem/BMRB connectors, ACS/RSC/Angewandte/NMRium/Quiz exporters |
| [build](lib/build.mjs) · [player](lib/player.html) · [lab](lib/lab.js) · [studio](lib/studio.html) | Offline single-file player bundler, 5-tab interactive NMR Lab and local Studio Pro workbench |
| [plots](lib/plots.js) · [panels](lib/panels.js) · [styles](lib/player.css) | Spectra, Δδ/NOE molecule overlays, J-arcs, tables, experimental bar, transcript and layout |
| [Skill](skills/nmr-step-walkthrough/SKILL.md) · [packaging](scripts/pack-skill.mjs) | Teaching instructions and standalone copy |

## 致谢 / Credits

讲解的写法学自 [nmr.tips](https://nmr.tips) 的解答方式：一次只讲一个推理动作，先观察再下结论。本项目只借鉴方法，没有使用该网站的题目、文字或图片。

License: MIT
