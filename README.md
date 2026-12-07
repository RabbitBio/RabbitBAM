# SWBAM

**面向神威异构众核平台的分布式 BAM/SAM 处理库与应用。**

SWBAM 在 MPI rank 间划分任务，在每个核组内由 MPE 调度、CPE 执行编解码与记录
处理。应用通过四条批处理流水线和可组合 operator 构建，复用输入后端、双缓冲、
BGZF 编解码、解析、批次生命周期管理与分布式输出。

当前维护 Sunway 版本，命令行程序名保留为 **`RabbitBAM-MPI`**。
旧单机/x86、旧 CGS 应用和旧 SDK 示例已退役；历史实现可从 Git 历史查阅。

## 功能

| 命令 | 功能 |
| --- | --- |
| `run_all` | SAM→BAM、BAM→SAM、BAM→BAM；BAM→BAM 可附加 MAPQ、FLAG、参考序列和长度过滤 |
| `flagstat` | 比对标志分类统计 |
| `stats --basic` | SN 摘要统计及排序状态检查，不等同于 SAMtools 完整 stats |
| `sort` | 坐标排序，支持内排与外排 |
| `collate` | 按 QNAME 聚合，支持内排与外排，不保证与其他实现具有相同组间顺序 |
| `fixmate` | mate 信息和标签修复；`-m` 生成后续 markdup 使用的 mate score |
| `markdup --stream` | 坐标有序输入上的流式重复标记；保留已有两遍回退与删除模式 |
| `dedup-workflow` | 使用阶段文件串联 collate、fixmate、sort、markdup |
| `dedup-pipeline` | 使用内存 BAM 中间态连接四阶段；不等同于全程有界内存处理 |
| `io-check` | 新 BAM read/write 流水线、count/filter、BGZF 校验及输入后端一致性检查 |
| `reblock` | 生成记录不跨 BGZF 块的 BAM 副本，供现有快速路径读取 |

具体选项以各子命令 `--help` 为准。SWBAM 并不实现 SAMtools 的全部命令和选项。

## 架构与目录

```text
input backend → MPI input plan → BAM/SAM read pipeline
             → CPE operator → MPE batch post-processing / app algorithm
             → BAM/SAM write pipeline → rank body sink → distributed output

swbam-sdk/              可独立构建、安装的库项目
  include/swbam/        公共类型、四条流水线及 operator 契约
  lib/{io,mpi,cpe,operators}/  MPE 实现
  slave/{core,operators}/ CPE 共享 codec、parser 和算子
  slave/slave_zlib/       神威适配的 CPE 编解码支持
  cmake/               Sunway 工具链及 SWBAM 安装包导出
  examples/            两个示例，也可单独 find_package 构建
swbam-app/              独立依赖 SDK 的应用项目
  commands/            转换、统计、fixmate 等命令
  algorithms/          sort/collate/markdup 的 MPE 算法
  pipelines/           两种去重编排
  slave/               四个应用专用算法 kernel
  include/             CLI 配置、应用接口和算法共享参数
  third_party/         CLI11
benchmark-support/      app/示例私有的分页 RAM 存储和 MPI 前后准备，不安装进 SDK
tools/                  正确性验证、内存与 CRC 探测工具
docs/                   架构契约、实验方案、结果与研究记录
ext/                    构建 SDK 时使用的 HTSlib/libdeflate 依赖
overleaf/               论文材料
```

**batch 层组合，record 层静态融合。** 例如解压、解析、count/filter 可以在一次 CPE
kernel 中完成；MPE 回调只发生在批次边界。双缓冲重叠输入预取与计算、压缩与上一批
输出，不表示同一核组的读写 CPE kernel 同时运行。

库的 MPE/CPE 公共布局在 `swbam-sdk/include/swbam/bam_types.h`；应用算法布局在
`swbam-app/include/algorithm_types.h`。SDK 不包含应用参数、CLI 或应用算法 kernel。

## 构建

需要 Sunway `swgcc`/`swg++`、athread、MPI、CMake ≥ 3.15，以及本仓库神威适配的
HTSlib 1.20 / libdeflate 1.20。不是直接在 x86 上运行的程序。

在仓库根目录执行：

```bash
# 依赖未构建时执行；需要本地可用的神威工具链。
bash build_ext_sw.sh

cmake -S . -B build_sunway_sduhpc \
  -DBUILD_SWBAM_EXAMPLES=ON \
  -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
cmake --build build_sunway_sduhpc -j 8
```

MPI 默认路径为 `/usr/sw/mpi/mpi_20220608_SEA`，可通过 `-DSUNWAY_MPI_ROOT=...`
指定。保留 `-DPLATFORM=sunway` 旧脚本兼容；不再提供 x86 平台分支。

默认产物：

- `RabbitBAM-MPI`：应用入口。
- `swbam-sdk-optimized-count`、`swbam-sdk-optimized-bam2bam`：两个 SDK 示例。
- `libswbam_io.a`、`libswbam_mpi_runtime.a`、`libswbam_cpe_runtime.a`：三个主核静态库。
- CPE kernel 以 object target 参与神威 hybrid 链接，不作为普通主核静态库打包。

验证/探测工具通过 `-DBUILD_SWBAM_TOOLS=ON` 开启。根目录只是便利的联合构建入口，
原来的 `build_sunway_sduhpc/RabbitBAM-MPI` 和两个示例路径保持可用。

### 独立构建 SDK 和 app

下面演示 app 仅通过安装包链接 SDK；两者可以放在不同的源码目录。

```bash
cmake -S swbam-sdk -B build_sunway_sduhpc/sdk \
  -DBUILD_SWBAM_EXAMPLES=OFF \
  -DCMAKE_INSTALL_LIBDIR=lib \
  -DCMAKE_INSTALL_PREFIX="$PWD/build_sunway_sduhpc/sdk-install"
cmake --build build_sunway_sduhpc/sdk -j 8
cmake --install build_sunway_sduhpc/sdk

cmake -S swbam-app -B build_sunway_sduhpc/app \
  -DCMAKE_PREFIX_PATH="$PWD/build_sunway_sduhpc/sdk-install" \
  -DCMAKE_TOOLCHAIN_FILE="$PWD/build_sunway_sduhpc/sdk-install/lib/cmake/SWBAM/SunwayToolchain.cmake"
cmake --build build_sunway_sduhpc/app -j 8
```

SDK 单独复制到其他位置时，用 `-DSWBAM_DEPENDENCY_ROOT=/path/to/ext` 指定已经构建的
神威依赖。安装包带三个主核静态库、通用 CPE 对象、HTSlib/libdeflate 静态依赖与
头文件，通过 `find_package(SWBAM CONFIG REQUIRED)` 和 `swbam::swbam` 使用。
MPI、athread 和神威工具链仍由目标环境提供。

## 运行示例

以下命令体需要通过集群的 MPI/作业启动器执行，不应在登录节点直接运行大数据任务。
`run_all` 根据输入格式和输出后缀选择转换方向。

```bash
./RabbitBAM-MPI flagstat -i input.bam --io-backend memory
./RabbitBAM-MPI run_all -i input.bam -o output.bam --compress-level 1
./RabbitBAM-MPI run_all -i input.bam -o filtered.bam --min-mapq 30 --compress-level 1
./RabbitBAM-MPI run_all -i input.bam -o output.sam
./RabbitBAM-MPI run_all -i input.sam -o output.bam --compress-level 1
./RabbitBAM-MPI io-check -i small.block-aligned.bam
```

如果 BAM 含有跨 BGZF 块的记录，先用以下命令生成记录对齐的副本，再将副本交给
`RabbitBAM-MPI` 或 SDK。子命令只在 rank 0 处理文件，建议申请一个 rank。
它保持记录顺序，不覆盖已有输出。

```bash
./RabbitBAM-MPI reblock -i input.bam -o input.block-aligned.bam
```

子命令不支持 `--storage ram`。它使用 HTSlib 跨块读出完整记录，并以压缩级别 1
重新写入。输入必须包含有效的 BGZF EOF 标记；若单条记录序列化后超过 65,280 字节，则不能放入 SWBAM 使用的
单个 BGZF 数据块，工具会报错。重分块后文件偏移发生变化，如需要 BAM 索引，请重新生成。

SWLS 示例（在构建目录，路径按实际部署位置调整）：

```bash
bsub.py swls -q q_share -I -b -J swbam_check \
  -N 1 -np 6 -cgsp 64 -share_size 14000 -cache_size 32 \
  -o io_check.log \
  -x LD_LIBRARY_PATH=../ext/htslib-1.20:../ext/libdeflate-1.20/build \
  ./RabbitBAM-MPI@online/guoshi/wzs/code/RabbitBAM/build_sunway_sduhpc \
  io-check -i ../performance_test/WES_0.25G.bam
```

普通四步去重的命令体：

```bash
./RabbitBAM-MPI collate -i input.bam -o name.bam -m 8G --compress-level 1
./RabbitBAM-MPI fixmate -i name.bam -o fixmate.bam -m --compress-level 1
./RabbitBAM-MPI sort -i fixmate.bam -o sorted.bam -m 8G --compress-level 1
./RabbitBAM-MPI markdup -i sorted.bam -o markdup.bam --stream -l 300 -m 8G --compress-level 1
```

这里 `fixmate -m` 表示生成 mate score，其他三个命令的 `-m 8G` 为算法内存配置；
`markdup -l` 必须按输入的实际读长/比对特点设置，不应对任意数据照搬示例。

`sort` 和去重流程的排序阶段默认使用精确划分，使各 rank **重分区后**的记录数
最多相差一条。内排和外排都复用有序 metadata，通过局部二分和 MPI 计数查询全局
分位点；外排只按需读 run 的 metadata。用 `--sample-splitters` 可切回规则采样。
两种模式不改变排序顺序或内外排选择，也不保证字节数或执行时间均衡。

## SDK 示例

两个示例默认使用真实磁盘；显式 RAM 模式由 MPI 前准备分片，MPI 内调用相同库入口：

| 示例 | 库入口与行为 |
| --- | --- |
| [sdk_optimized_count.cpp](swbam-sdk/examples/sdk_optimized_count.cpp) | `RunRecordCountPipeline`：CPE 解压、解析为可复用 `bam1_t` 并计数，不执行完整 flagstat |
| [sdk_optimized_bam2bam.cpp](swbam-sdk/examples/sdk_optimized_bam2bam.cpp) | `RunBamTransformPipeline`：BAM read → 打包 → BAM write，压缩 body 写入 rank body sink；磁盘默认 spool，RAM 模式使用分页 RAM 文件 |

命令体分别是 `./swbam-sdk-optimized-count input.bam` 和
`./swbam-sdk-optimized-bam2bam input.bam -o output.bam`。后者生成可解析的完整 BAM。

## I/O、计时与限制

- 默认使用真实磁盘输入/输出。显式 `--storage ram` 使用私有分页存储池，MPI 前
  预加载本 rank 输入；MPI 内正常处理，MPI 结束后按全局偏移保存完整输出。
  例如 `--storage ram --ram-capacity 8G --ram-ranks 6 --ram-session /abs/unique-session`。
  存储容量每 rank 必须显式指定，算法 `-m` 工作区另计；容量不足报错，不自动落盘。
  `--no-dump` 只跳过 RAM 模式最终保存，不省略完整输出的构建。
- `[swbam-e2e rank=...]` 从 MPI_Init 前计到 MPI_Finalize 后，取 rank 最大值；
  包含 MPI/athread、算法、RAM 临时与输出 I/O、正常清理，不扣时间。
  `[swbam-processing rank=...]` 从 MPI_Init 返回后计到 MPI_Finalize 调用前，
  包含正常处理与清理，排除 MPI 初始化和退出；两种区间分别取 rank 最大值。
  历史 `core`、`4.3`、`4.1~4.6` 仍是诊断/历史口径，不是该新端到端成绩。
- Standalone 命令提供 `--io-backend memory|posix|mpiio|auto`，输出可选
  `--io-output-backend memory|mpiio`；具体支持范围以命令帮助为准。
- `run_all`、`sort`、`collate`、`fixmate`、`markdup`、`flagstat`、`stats` 和
  `dedup-workflow` 还支持 `--io-backend rank-memory`：按全局 BGZF 计划只预加载
  本 rank 的压缩块；`run_all` 的 SAM→BAM 按完整文本行预加载本 rank 区间。
  计算期间不回退读盘。这些是磁盘模式的输入缓存选项，不与 `--storage ram` 混用；
  缓存准备在 MPI 内发生，计入端到端耗时，不再扣减。
  大数据转换建议使用 `--io-output-backend mpiio`，避免最终 root 全量 gather。
  rank body 默认分批写入 spool；显式选择 memory body 时，完整 body 仍需驻留，
  不能将分片输入等同于有界内存输出。
- `--rank-body-backend memory|spool|auto` 控制 rank 本地输出缓存；其临时目录
  由 `--rank-body-temp-dir` 指定，与 sort/collate 的 `-T` 外排临时文件独立。
- standalone fixmate 使用内存输入及显式 memory body 时，初始输出容量预留为
  本 rank 压缩输入的两倍，避免增加 mate 标签后第一次扩容同时持有旧、新输出。
  预留仍计入 4.2 初始化，未改变算法；输出超过预留时仍沿用原扩容行为。
- RAM 和磁盘最终输出均完整读取 rank body，再按全局偏移写入最终文件，保留
  header、完整 body 和 EOF；每次至多使用 8 MiB 工作缓冲，消费后回收源存储，
  不聚集整份输出到 root，也不以页引用代替最终读写。
  sort/collate 外排及边界/延后缓存的临时数据在 RAM 模式中实际存进同一个 RAM 池。
- **要求单条 BAM record 不跨 BGZF block**。一般来源的 BAM 不保证满足此条件；
  可先用 `reblock` 对齐记录，再用 `io-check` 检查小输入。
- BAM record 长度、批容量和 CPE scratch 有边界限制；不能将流式输入等同于支持
  任意大小单条记录。全局 BGZF 索引、内存输入/输出及算法状态仍需计入容量规划。
- 默认 BAM 压缩 level 1。正式性能结果应记录数据、资源、压缩配置、版本和计时范围。
- `io-check` 是诊断，不是性能基准：它重复读取并用 MPE 校验 CRC 和结果，建议用小数据。

## 文档

- [流水线数据契约与整体架构](docs/swbam流水线数据契约与整体架构.md)
- [SDK 使用说明](docs/swbam_sdk使用说明.md)
- [实验方案](docs/swbam实验方案.md)与[结果目录](docs/results/)
- [RAM 存储与端到端重构验证](docs/results/RAM_存储与端到端重构验证.md)
- [大共享内存及工具说明](docs/swbam工具使用说明.md)

实验结果与论文草稿包含历史版本信息，应以对应测试记录中的版本、命令和计时口径为准。
