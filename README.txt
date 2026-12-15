实验一（S10，四算法配对比较，独立于原 --algorithm 模式）
python main.py cdr
python main.py cdr --execute
第一条只预览，第二条运行。默认每档10000次，可用 --repeats、--seed 和 --output 调整。
在各自结构全部节点中无放回抽取故障，含目标。两步版本共享154节点样本，f=0..154，
Chen 和 Zhang 仅运行 f=0..19。可用 --workers 8 并行计算各档。
Chen 和 Zhang 共享19节点样本。Zhang 固定 p=0.5，p1=p2=0.5，含两端在内各档均按症状诊断。
算法不接收实际故障比例。相同故障数在不同规模结构中的故障密度不同。
无修复版本第一阶段未判定直接计错，完整版本替换并只重测目标一次。
output/cdr_s10_154_p05/cdr_percent.csv 为百分数，未运行处留空。counts.csv 的 CDR 是0到1的小数。
twostep_no_repair.csv 单独列出无修复结果及百分数。
errors=FP+FN+failed，failed_faulty 是 failed 的子集。每档 JSON 为汇总断点，不保存逐次样本。
重复执行可复用完成档位。改变配置或源代码后请选择新目录。
以下为原版命令说明，其抽样和先验设置不适用于 cdr 子命令。

项目用途：统一比较局部诊断与全局诊断。

十、Zhang 2025 概率局部诊断（新增）
来源：A Probabilistic Approach for Local Diagnosis in Large Multiprocessor Systems，
DOI 10.1109/TON.2024.3520303。模块zhang2025_local.py，入口--algorithm zhang。
按Theorem 2及公式(3)(4)边缘化计算精确MAP后验比，不把Algorithm 3的O(1)项当作0。
抽象模块支持a/b两类分支；星图无四环，使用a=n-1、b=0，复用Chen结构构造器。
S10为19节点、18次有向测试；默认所有节点先验p固定0.01，故障测试者p1=p2=0.5，
与现有PMC仿真环境一致。这里的概率先验与Yang整数参数--p无关，不随实际故障数改变。
按当前局部实验口径，在算法自身结构内均匀抽取固定故障数（包括目标参与抽样），
因此是固定先验下的故障数压力测试，不是原论文独立Bernoulli故障分布的复现实验。
诊断只使用症状和预设概率，不接收实际故障数/标签，不执行修复或重测。
默认每档5000次，计时次数跟随；沿用目标点CDR/FNR、FNR空值、逐次计时及断点续跑。
diagnosability=9仅作为MLDA的参考界及计时档位，不能称为精确MAP的确定性诊断保证。
计划、概率、版本及结构依赖哈希写入config.json；改变源码须使用新输出目录。

预览Zhang（无正式实验）：
python main.py --algorithm zhang --n 10 --fault-start 0 --fault-end 19
正式运行Zhang：
python main.py --algorithm zhang --n 10 --fault-start 0 --fault-end 19 --output output/zhang_p001 --execute
与twostep在共同故障数范围运行：
python main.py --algorithm twostep zhang --n 10 --fault-start 0 --fault-end 19 --output output/twostep_zhang_p001 --execute
注意两算法各自在自身154/19节点结构中抽取相同数量故障，故障密度不同。
低故障档位目标故障样本较少，解释FNR时应查看TP/FN计数；0故障档位FNR为空。
测试：python -m unittest discover -s tests -v

一、代码结构（仅一个实验入口）
main.py                   主程序：星图、故障抽样、PMC症状、实验循环、指标、计时、保存。
twostep_local.py          自己的twostep：目标局部扩展树及诊断/修复重测。
chen2025_onestep.py       Chen局部算法：三类分支结构及LDA；完整星图中用Type a树。
yang2026_global.py        Yang全局算法：全局判定、修复重测和其故障模式相关规则。
zheng2026_global.py       Zheng全局算法：DAPMC及其复合故障模式相关规则。
liu2026_tsfd_global.py    Liu全局算法：TSFD，默认对齐作者源码实际调用。
tests/test_experiments.py 小图与接口验证，不含正式大规模实验结果。
output/                   历史结果与新的实验结果；重构未删除历史结果或原始数据。

二、设置实验
默认n=10；全部局部算法及Liu/Zheng每档1000次，Yang每档5000次；计时次数默认跟随每档次数。默认常量位于main.py开头，
也可使用以下命令参数，不必修改算法模块。
--algorithm twostep/chen/yang/zheng/tsfd，可同时选择多个；默认只预览计划，--execute才真正运行。
局部算法必须指定--fault-start a --fault-end b，包含a、b，每次增加1。
所有局部算法先独立随机目标状态，再在其余节点无放回抽取k个故障，目标另计。
twostep详见第十节，Chen/Zhang详见第十一节。
范围超过结构节点数时立即报错，不会无限采样。n=10,t=9时twostep有154节点，Chen有19节点。
仅局部实验时使用星图邻接规则构树，不枚举完整的n!节点；全局实验才构造完整星图。
main.py内DIAGNOSABILITY_FACTORS固定为0.5、1、1.5、2、2.5、3，故障数向下取整。
全局故障从整个网络中设置；不能以局部图冒充完整星图。

三、命令示例（在脚本所在目录的Shell终端运行，不要在Python的>>>中输入）
依赖安装：python -m pip install -r requirements.txt
测试：python -m unittest discover -s tests -v

twostep预览，0—50仅为示例，实际实验时自行替换a/b：
python main.py --algorithm twostep --n 10 --fault-start 0 --fault-end 50
正式运行：
python main.py --algorithm twostep --n 10 --fault-start 0 --fault-end 50 --execute

Chen示例：
python main.py --algorithm chen --n 10 --fault-start 0 --fault-end 18 --execute
共同范围内比较两种局部算法：
python main.py --algorithm twostep chen --n 10 --fault-start 0 --fault-end 18 --execute

Yang全局预览（沿用g=2、p=1）：
python main.py --algorithm yang --n 10 --g 2 --p 1 --sampler guarded-star --certificate-mode simulation-parameters
服务器正式运行：
python3 -u main.py --algorithm yang --n 10 --g 2 --p 1 --sampler guarded-star --certificate-mode simulation-parameters --max-nodes 3628800 --execute

Zheng条件采样预览：
python main.py --algorithm zheng --n 10 --sampler protected-edge
Zheng无约束压力测试（不再享有复合条件保证）：
python3 -u main.py --algorithm zheng --n 10 --sampler unconditional --max-nodes 3628800 --execute

默认output/comparison/算法名_n维度/下保存本次结果。
换故障范围、参数或代码版本时，用--output指定一个新目录，避免混用数据。
停止后执行相同命令会跳过已保存记录；已有完成记录不重复诊断。
配置文件包含算法和主程序哈希，版本不一致时拒绝复用。
正式实验无需改repeats；小图调试可显式用--repeats 2 --timing-repeats 2。
不加--execute的预览不构建完整图，也不执行诊断。

四、诊断度、计时
twostep：3t-4；n=10,t=9时为23。
Chen：a+2b+floor(c/2)，在n=10完整星图的Type a结构中为9。
Yang：Theorem8条件下界floor((g*n!-p)/(n+g-2))，不是无条件精确诊断度；g=2,p=1,S10时725759。
Zheng：Theorem3，g=1,r=2,n>=5时4n-9；S10时31。不擅自外推到其他g/r。
若诊断度档位在指标范围中且其重复次数足够，复用该档所需次数的计时；
否则额外增加独立的诊断度档位计时，不改变原指标范围。默认计时次数跟随--repeats，
Liu/Zheng默认1000次。可用--timing-repeats显式指定其他次数。
计时仅包含算法调用、修复重测及条件参数提供器，不含建图、抽样和初始症状生成。
保留逐次纳秒耗时，总耗时为逐次求和，平均耗时=总耗时/实际完成次数。
不足配置的计时次数时只报告部分实测，不能称为已完成全部计划次数的平均。

五、结果口径
summary.json：每档实验完成次数、状态、目标点指标、全网指标，以及诊断度档位总/平均耗时。
results.txt：可直接查看的表格。
trials.jsonl：逐次计数、纳秒耗时、阶段、修复次数、停止原因/采样失败原因。
config.json：配置、故障空间、诊断度适用范围、代码哈希。
FNR统一为FN/(TP+FN+unknown_faulty)，其中FN仅指实际故障且明确判正常。
miss_rate_including_unknown=(FN+unknown_faulty)/(TP+FN+unknown_faulty)，另列保守漏识别率。
CDR=(TP+TN)/全部评估数；未知不能删除、不能默认正常。
coverage表示已分类比例；unknown_faulty/unknown_healthy分别记录未判定故障/正常节点。
FNR实际故障分母为0时为空，不能记成0。
全局主指标覆盖全部节点；另列固定目标点指标，便于与局部单目标对照。
局部主指标只评估目标节点，不能将局部结构内其他节点当作已被诊断。
所有比率先累计计数再相除，不能平均逐次FNR。
旧Yang驱动中FNR曾包含未判定；重构后此项改名miss_rate_including_unknown，避免与严格FN混淆。

六、必须保留的实验限制
--sampler conditional：均匀采样后按各论文条件拒绝；高故障档位可能采不到合格样本。
--sampler guarded-star：只用于Yang，构造满足g-good-neighbor约束的故障集合，不是均匀条件分布。
--sampler protected-edge：只用于Zheng，保留一条正常边、强制边界故障后补足并验证复合条件。
S10该构造至少需要16个边界故障，因此15故障档位不可用，会记录sampling_failed，不造数据。
--sampler unconditional：无条件压力测试，不能按条件论文的理论保证解读。
Yang --certificate-mode none（默认）：无额外条件信息，条件不足时保留未判定。
simulation-parameters：明确由仿真真值提供Algorithm2条件所需规模信息；不把标签给判定器，
但仍是有额外信息的实验，不能宣称完全由症状产生。条件不成立仍会停止而保留未知。
不能把Yang缺少条件验证导致的不完整分类，直接当成论文算法准确率。
采样失败会记录原因并停止该档，继续其他档；该档未完成5000次，不能伪装成完成。
完整S10仍是NetworkX后端，默认max-nodes=100000防误启动；确需大内存服务器时显式调高。
没有在本次重构中重跑10维批量实验，不保证多进程加速或小内存可行。

七、远程运行
此次文件整理在本机工作目录完成，VS Code远程目录不会自动更新。
向服务器同步main.py和五个算法模块即可；不再使用旧run_*脚本或star_and_pancake.py。
旧版本实验结果留在output中，仅作历史记录，不能与新指标定义混用。

八、新增Liu TSFD全局基线
来源：https://github.com/LLWWFF/TSFD
固定提交：74957f482c6ca2ab543b0ab279f10722d62cf705。
诊断逻辑对照TSFD.py，实际调用对照tool.py，PMC对照PMC_test.py，
故障采样对照fault_injection.py。没有执行作者的main.py，不导入其评分函数。
原仓库tool.py调用calculate_metrics时实际故障集/预测集的实参顺序与形参含义相反；
本项目仍由主程序按统一的实际真值计算CDR和FNR，不复用该评分调用。

默认--tsfd-variant source：候选频次>=n-3，对齐作者tool.py实际调用；
--tsfd-variant paper：所有至少被指控一次的节点为候选，对齐论文Algorithm2。
两种版本都按首次出现顺序遍历候选快照，并动态删除候选，不同步过滤或反复迭代。
集合仅加速成员判断，不改变顺序。删除了作者调试print，避免日志影响性能。
TSFD直接采集稀疏症状{测试者:[被其报告为故障的邻居]}，与统一PMC模型一致。
初始症状采集不计入诊断时间，诊断不读取故障真值、不修复节点。

默认h=1（参数名沿用--g）、r=2；Theorem1诊断度4n-9，S10为31。
显式--r 3时使用Theorem2的6n-15，S10为45。其他h/r组合不擅自外推公式。
S10默认六档故障数为15、31、46、62、77、93，每档1000次；31档记录1000次诊断耗时。

重要差异：作者源码fault_injection.py要求每个节点至少有一个正常邻居，
不检查正常网络至少r个分量。因此TSFD默认--sampler source-conditional，
有界均匀拒绝采样对齐这一源码条件，配置中bound_condition_enforced=false。
该源码实验不能表述为已经满足论文h-extra r-component条件。
--sampler conditional改为按论文复合条件采样；某些档位可能不可采到，程序记录失败。
--sampler protected-edge提供显式构造，但只保证隔离指定边，仍须验证全部r个分量，
r=3时可能不能采到合格样本。--sampler unconditional为普通无约束压力测试。
采样分布、算法版本、条件是否强制、阈值、固定提交号均进入config.json。

预览（不执行）：
python main.py --algorithm tsfd --n 10
源码口径，正式运行（须确认完整星图的资源需求）：
python3 -u main.py --algorithm tsfd --n 10 --max-nodes 3628800 --execute
切换论文伪代码与复合条件：
python main.py --algorithm tsfd --n 10 --r 3 --tsfd-variant paper --sampler conditional
正式结果仍统一写output/comparison/tsfd_n10/，支持原有断点续跑和目标/全网评分。
修改版本或采样条件时必须用--output指定新目录，避免混用结果。

九、Liu与Zheng的1-extra 2-component、1000次实验（当前需求）
两者均默认h/g=1、r=2、n=10，诊断度4n-9=31。
0.5倍为15.5，故障数必须为整数，本项目统一向下取整成15；其余为31、46、62、77、93。
每档1000次，共6000次；31故障档同时用作1000次计时，不重复另跑5000次。
改变--repeats时，默认计时次数一起改变；只有显式设置--timing-repeats才可不同。
全局CDR/FNR使用累计计数相除。在固定网络大小和每次相同故障数下，
这分别等于1000次单次CDR/FNR的算术平均；不是平均单目标的空FNR。

仅预览（不建全图）：
python main.py --algorithm tsfd --n 10 --g 1 --r 2 --repeats 1000 --timing-repeats 1000
python main.py --algorithm zheng --n 10 --g 1 --r 2 --repeats 1000 --timing-repeats 1000

若做统一全网均匀随机故障压力测试，可分别执行（需要大内存服务器）：
python3 -u main.py --algorithm tsfd --n 10 --g 1 --r 2 --repeats 1000 --timing-repeats 1000 --sampler unconditional --max-nodes 3628800 --output output/r2_1000_uniform --execute
python3 -u main.py --algorithm zheng --n 10 --g 1 --r 2 --repeats 1000 --timing-repeats 1000 --sampler unconditional --max-nodes 3628800 --output output/r2_1000_uniform --execute
这两个命令使用相同故障分布和逐次随机种子，但并未强制论文复合故障条件。
因此只能表述为以条件诊断度为基准的无约束压力测试，不是条件理论保证实验。

若严格保持论文复合条件，将--sampler改为conditional；可能找不到合格样本而记录失败。
不能自动放宽条件来补足1000次。protected-edge在S10中需16个边界故障，不能生成15故障样本。
Liu默认source-conditional只要求每个节点至少有一个正常邻居；Zheng默认conditional
要求至少2个正常分量且每个至少2节点。默认采样条件不同，不应直接当作同分布比较。
本次调整未启动10维正式实验。输出使用新目录，防止与旧的r=3/5000次数据混用。

十、twostep：随机目标状态、每次构树及修复统计（当前需求）
默认命令：python main.py --algorithm twostep --execute
默认n=10、t=9，k=0..50（包含端点、步长1），每档1000次，共51000次。
预览时不加--execute。可用--fault-start/--fault-end/--repeats调整范围及次数。

每次试验严格按以下流程：
1. 目标身份固定为星图标准排列节点；先独立以50%概率设置其真实状态。
2. 在该目标周围重新构造本次实际诊断使用的树，计construction_ns。
3. 从树内目标之外的节点随机无放回抽取k个故障，保留第一步的目标状态。
4. 生成初始PMC症状，不计入诊断时间。
5. 调用twostep进行状态判定，含必要的邻居修复、重测，计decision_ns。
6. 在计时结束后评分、统计修复、写结果。
故障数k不包含目标；actual_total_fault_count=k+int(target_faulty_before_diagnosis)。
因此k=0也可能有一个故障目标；k=23时结构内实际总故障数为23或24。
诊断度3t-4=23仍指论文中的总故障界；此实验k=23只作用户指定计时档位，
不能表述为所有该档样本均处于总故障不超过23的理论保证范围。
计划检查时的原型构树、主程序结构准备和打印不计入逐次构树时间。

指标与耗时：
每档CDR=目标判断正确次数/完成次数；FNR=FN/(TP+FN)，分母是目标实际故障次数。
随机目标约一半故障，不强制每1000次恰好500次；分母为0时FNR为空。
diagnosis_ns=construction_ns+decision_ns，使用两段计时的和，排除中间故障和初始症状生成。
23档默认复用其1000次实验，summary.json分别给出总/平均构树、判定及合计诊断时间。
不应把脚本总耗时或故障生成时间当成算法诊断时间。

每档repair_statistics：
total_repaired_nodes：所有试验中执行修复的节点数总和，不跨试验按身份去重。
mean_repaired_nodes=total_repaired_nodes/完成次数。
mean_repaired_node_fraction：逐次修复节点数/逐次树节点数的平均；S10等价于总修复数/(完成次数*154)。
repair_trigger_count：至少执行一次修复的试验次数。
repair_trigger_rate=repair_trigger_count/完成次数。
actually_faulty_repaired_nodes：所修复节点中，修复前实际故障的节点数总和。
超出理论界限时候选节点未必实际故障，所以修复操作数与实际修好的故障数分开保存。
逐次记录另含repaired_nodes、repaired_node_count、repaired_node_fraction、repair_triggered。
修复统计写入summary.json，并在results.txt中逐档列出。

本次更新只修改了代码及验证试验，没有运行新的51000次正式实验。
与旧twostep的目标参与固定总量抽样、仅判定计时的口径不同，请使用新输出目录。
例如：
python main.py --algorithm twostep --n 10 --fault-start 0 --fault-end 50 --repeats 1000 --timing-repeats 1000 --output output/twostep_random_target_1000 --execute
服务器更新时同步main.py与twostep_local.py；原始数据与旧实验结果无需删除。

十一、Chen与Zhang局部实验：独立随机目标、0—18额外故障、1000次
两种算法在S10都使用19节点结构（目标1个，其余18个）。
本次明确采用与twostep相同的口径：先独立以50%概率设置目标故障状态，
每次重新构树，再从其余18节点设置k个故障，实际总故障数=k+目标状态。
因此额外故障范围应为0—18，共19档，不是0—19或51档。
默认每档1000次，在k=9档复用1000次记录计时；实际总故障数为9或10。
计时为每次construction_ns+decision_ns，不包括故障抽样、初始症状、评分和文件写入。
summary.json的timing_at_diagnosability包含累计/平均构树、判定及合计诊断时间。
FNR=FN/(TP+FN)，先汇总目标实际故障次数再相除，不把正常目标的单次FNR记成0求平均。
Chen无修复；Zhang无修复；twostep的额外修复统计仍保留。
Zhang依然使用Theorem2精确MAP，不切换成MLDA；9仅作为MLDA参考界和计时档位。
Zhang解码先验仍为p=0.01，当前目标实际故障率0.5、其余节点固定k故障。
这是按统一协议的模型外压力测试，不是对其独立Bernoulli先验假设的原样复现实验。
不因修改实验分布而静默调整作者解码先验或诊断规则。

Zhang运行示例（脚本所在目录）：
python3 -u main.py --algorithm zhang --n 10 --fault-start 0 --fault-end 18 --repeats 1000 --timing-repeats 1000 --output output/zhang_random_target_1000 --execute
Chen运行示例：
python3 -u main.py --algorithm chen --n 10 --fault-start 0 --fault-end 18 --repeats 1000 --timing-repeats 1000 --output output/chen_random_target_1000 --execute
使用新输出目录，避免与旧的包含目标的固定总故障数结果、仅判定耗时混用。
本次修改未启动19000次正式实验；请将更新main.py同步到服务器后运行。

十二、twostep按诊断度倍数实验
新增--local-range-mode multiples，原count模式仍按整数范围逐个递增。
S10、t=9时参考诊断度23，六档0.5、1、1.5、2、2.5、3倍，向下取整为11、23、34、46、57、69。
倍数模式不同时设置--fault-start/--fault-end，防止产生歧义。
仍按已确认口径：目标先独立以50%概率故障，故障档位表示其余节点的额外故障数。
实际总故障数为k或k+1，因此1倍档也可能有24个实际故障，不能称全部处于23故障理论保证范围。
每档1000次，共6000次；CDR=正确次数/1000，FNR=FN/目标实际故障次数。
目标正常的试验不作为单次0 FNR去求平均，FNR由全部故障目标试验累计得出。
23档复用1000次计时，仍为构树加判定（含修复重测）；保留修复数、节点占比与触发率。
结果表增加“倍数/档位”列，config记录range_mode=multiples，不能与旧count模式结果混用。

预览：
python main.py --algorithm twostep --n 10 --local-range-mode multiples
执行：
python3 -u main.py --algorithm twostep --n 10 --local-range-mode multiples --repeats 1000 --timing-repeats 1000 --output output/twostep_multiples_random_target_1000 --execute
服务器中请在main.py所在目录执行，或给脚本及--output都填写完整路径。
