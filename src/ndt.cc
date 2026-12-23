/*
 * fbts-ndt.cc  --  Packet-level, closed-loop ns-3 model of the Paper A system
 * ("Separating the Load and Staleness Effects of In-Band Telemetry on
 *  Monitoring and Routing in Network Digital Twins").
 *
 * Purpose: run R1, the closed-loop check in a standard simulator. The same
 * twin, controller and measures as the custom fluid engine are run on ns-3
 * point-to-point links with drop-tail FIFO queues, in three conditions:
 *   IN   telemetry bytes in the queues; the twin sees each sample when it arrives
 *   LOAD telemetry bytes in the queues; the twin sees each sample after the
 *        propagation delay of its path only (dropped samples still arrive)
 *   FREE telemetry out of band; the twin sees each sample after propagation only
 *
 * Forwarding: no IP stack. Each packet carries a tag naming its path and hop,
 * and every node forwards it on the point-to-point device toward the next
 * node of that path (source routing). Queues are the standard ns-3
 * DropTailQueue inside PointToPointNetDevice, sized in bytes.
 *
 * Aligned with the fluid engine (fbts-repo b88a572 + patch 0003) row by row;
 * see docs/FLUID_MAPPING.md. Rule numbers in [brackets] refer to its rows.
 * Differences that remain: backbone overflow drops whole samples here (bytes in
 * the engine); packets keep the path they were generated on; delays are real
 * packet delays; ON/OFF flips and arrivals are in continuous time; ns-3 streams.
 *
 * Options added for the robustness studies (replication/PaperA_robustness), all off by
 * default, so that a run without them is the run of the earlier releases:
 *   --infofree      the devices send no telemetry; the controller acts on the prior
 *   --anchorT=0.5   confidence-anchored controller (Online Resource 1, Section S8), T in s
 *   --queue         droptail (default), fifo, prio (production first, one buffer per class)
 *                   or prio_shared (production first, one buffer)
 *   --replace       a new sample takes the place of a waiting sample of the same device
 *
 * Model 2 (--model=2, the model of the ns-3-only paper). It changes four things:
 *   --phase=random  each device samples at its own random phase (model 1: all at once)
 *   --linkobs=int   production packets measure the queueing delay of every backbone link
 *                   they cross; the router where they leave the backbone averages these
 *                   per link and adds them to the next telemetry sample that passes it
 *                   (model 1, "send": a sample reads the links when it is sent)
 *   LOAD            is symmetric: a dropped sample reaches the twin with everything it
 *                   would have carried
 *   --out2          a row with packet-level measures and readings every 10 ms
 * Two more conditions separate the parts of the staleness effect:
 *   LATE   as IN, but a dropped sample still arrives, after the wait of a full queue
 *   PROBE  as IN, but a sample takes only 2 bytes on the wire: the delay without the load
 * More options: --taus (a rate per tier), --estimator, --oracle, --trigger, --load,
 * --payloadDiv, --param=key=value,..., and the queues tel, tel_shared, cbs, cbs_shared.
 *
 * Usage:
 *   ./ns3 run "fbts-ndt --scenario=/abs/path/nsfnet_A.scn --scale=1 --tau=2
 *              --condition=IN --seed=7 --out=/abs/path/runs.csv"
 */

#include "ns3/core-module.h"
#include "ns3/network-module.h"
#include "ns3/point-to-point-module.h"

#include <algorithm>
#include <array>
#include <deque>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

using namespace ns3;

NS_LOG_COMPONENT_DEFINE("FbtsNdt");

// ---------------------------------------------------------------------------
// Packet tag: what the packet is and where it is on its path
// ---------------------------------------------------------------------------
class FbtsTag : public Tag
{
  public:
    uint8_t kind{0};     // 0 = production, 1 = telemetry
    uint16_t dev{0};     // device index
    uint8_t path{0};     // 0 primary, 1 alternative, 2 telemetry path
    uint8_t hop{0};      // index of the node that holds the packet now
    uint64_t genNs{0};   // generation time
    uint32_t sample{0};  // telemetry sample id

    static TypeId GetTypeId()
    {
        static TypeId tid = TypeId("ns3::FbtsTag").SetParent<Tag>().AddConstructor<FbtsTag>();
        return tid;
    }

    TypeId GetInstanceTypeId() const override
    {
        return GetTypeId();
    }

    uint32_t GetSerializedSize() const override
    {
        return 1 + 2 + 1 + 1 + 8 + 4;
    }

    void Serialize(TagBuffer i) const override
    {
        i.WriteU8(kind);
        i.WriteU16(dev);
        i.WriteU8(path);
        i.WriteU8(hop);
        i.WriteU64(genNs);
        i.WriteU32(sample);
    }

    void Deserialize(TagBuffer i) override
    {
        kind = i.ReadU8();
        dev = i.ReadU16();
        path = i.ReadU8();
        hop = i.ReadU8();
        genNs = i.ReadU64();
        sample = i.ReadU32();
    }

    void Print(std::ostream& os) const override
    {
        os << "kind=" << int(kind) << " dev=" << dev << " path=" << int(path)
           << " hop=" << int(hop);
    }
};

// ---------------------------------------------------------------------------
// Scenario (see scenarios/SCENARIO_FORMAT.md)
// ---------------------------------------------------------------------------
struct TierSpec
{
    std::string name;
    uint32_t payload{4096}; // bytes on the wire per sample
    double amax{0.5};       // twin-age limit (s)
    double dmax{0.1};       // production deadline (s)
    double fmin{0.95};
    double theta{1.0};
    double sigma{0.3};
    double weight{1.0};     // weight in J_MC
};

struct DeviceSpec
{
    int id{0};
    int tier{0};
    int edge{0};
    int dst{0};
    double accessCapS1{0}; // bit/s at s = 1
    double accessProp{0};  // s
    double meanRateS1{0};  // bytes/s at s = 1
    double f0{1.0};
    double mu[4]{1, 1, 1, 1};
    std::vector<int> paths[2]; // router sequences, edge ... dst
};

struct LinkSpec
{
    int a, b;
    double capS1; // bit/s at s = 1
    double prop;  // s
};

struct Scenario
{
    std::string name;
    int routers{0};
    std::vector<LinkSpec> links;
    std::map<int, int> twinOf; // edge router -> twin router
    std::map<int, std::vector<int>> telPath; // optional: edge router ... twin router
    std::vector<TierSpec> tiers;
    std::vector<DeviceSpec> devices;
    std::map<std::string, double> params;

    double Param(const std::string& k, double def) const
    {
        auto it = params.find(k);
        return it == params.end() ? def : it->second;
    }

    int TierIndex(const std::string& n) const
    {
        for (size_t i = 0; i < tiers.size(); ++i)
        {
            if (tiers[i].name == n)
            {
                return int(i);
            }
        }
        NS_FATAL_ERROR("unknown tier " << n);
        return -1;
    }
};

static Scenario
LoadScenario(const std::string& file)
{
    std::ifstream in(file);
    NS_ABORT_MSG_IF(!in, "cannot open scenario " << file);
    Scenario sc;
    std::string line;
    std::map<int, int> devIndex;
    while (std::getline(in, line))
    {
        auto hash = line.find('#');
        if (hash != std::string::npos)
        {
            line = line.substr(0, hash);
        }
        std::istringstream ss(line);
        std::string key;
        if (!(ss >> key))
        {
            continue;
        }
        if (key == "VERSION")
        {
            int v;
            ss >> v;
            NS_ABORT_MSG_IF(v != 1, "scenario VERSION must be 1");
        }
        else if (key == "NAME")
        {
            ss >> sc.name;
        }
        else if (key == "ROUTERS")
        {
            ss >> sc.routers;
        }
        else if (key == "LINK")
        {
            LinkSpec l;
            ss >> l.a >> l.b >> l.capS1 >> l.prop;
            sc.links.push_back(l);
        }
        else if (key == "TWIN")
        {
            int e, t;
            ss >> e >> t;
            sc.twinOf[e] = t;
        }
        else if (key == "TELPATH")
        {
            int e, x;
            ss >> e;
            while (ss >> x)
            {
                sc.telPath[e].push_back(x);
            }
        }
        else if (key == "TIER")
        {
            TierSpec t;
            ss >> t.name >> t.payload >> t.amax >> t.dmax >> t.fmin >> t.theta >> t.sigma >>
                t.weight;
            sc.tiers.push_back(t);
        }
        else if (key == "DEVICE")
        {
            DeviceSpec d;
            std::string tier;
            ss >> d.id >> tier >> d.edge >> d.dst >> d.accessCapS1 >> d.accessProp >>
                d.meanRateS1 >> d.f0 >> d.mu[0] >> d.mu[1] >> d.mu[2] >> d.mu[3];
            d.tier = sc.TierIndex(tier);
            devIndex[d.id] = int(sc.devices.size());
            sc.devices.push_back(d);
        }
        else if (key == "PATH")
        {
            int id, which, r;
            ss >> id >> which;
            NS_ABORT_MSG_IF(!devIndex.count(id), "PATH before DEVICE " << id);
            NS_ABORT_MSG_IF(which != 0 && which != 1, "PATH index must be 0 or 1");
            auto& p = sc.devices[devIndex[id]].paths[which];
            while (ss >> r)
            {
                p.push_back(r);
            }
        }
        else if (key == "PARAM")
        {
            std::string k;
            double v;
            ss >> k >> v;
            sc.params[k] = v;
        }
        else
        {
            NS_FATAL_ERROR("unknown scenario keyword " << key);
        }
    }
    // checks
    for (auto& d : sc.devices)
    {
        for (int j = 0; j < 2; ++j)
        {
            NS_ABORT_MSG_IF(d.paths[j].size() < 2, "device " << d.id << " path " << j);
            NS_ABORT_MSG_IF(d.paths[j].front() != d.edge || d.paths[j].back() != d.dst,
                            "device " << d.id << " path " << j << " must run edge..dst");
        }
        NS_ABORT_MSG_IF(!sc.twinOf.count(d.edge), "no TWIN for edge router " << d.edge);
    }
    return sc;
}


// ---------------------------------------------------------------------------
// Queue for the priority and latest-sample studies. Waiting packets only: the
// packet in transmission has left the queue (service is not preemptive).
// Production always stands before telemetry when prio is set.
// ---------------------------------------------------------------------------
class ClassQueue : public Queue<Packet>
{
  public:
    static TypeId GetTypeId()
    {
        static TypeId tid = TypeId("ClassQueue").SetParent<Queue<Packet>>().AddConstructor<ClassQueue>();
        return tid;
    }

    bool prio{false};     // production first
    bool telFirst{false}; // telemetry first
    // Credit-based shaper, work-conserving: telemetry goes first while its credit is
    // not negative; the credit grows at the reserved rate while telemetry waits
    bool cbs{false};
    double idle{0};   // reserved rate, bit/s
    double credit{0}; // bits
    double tCredit{0};
    bool perClass{false};

    void Accrue()
    {
        double now = Simulator::Now().GetSeconds();
        credit += idle * (now - tCredit);
        tCredit = now;
        if (bytes[1] == 0)
        {
            credit = std::min(credit, 0.0);
        }
    }

    bool PickTelemetry() const
    {
        return bytes[1] > 0 && (bytes[0] == 0 || credit >= 0);
    }

    // first waiting packet of a class
    Queue<Packet>::ConstIterator First(uint8_t kind) const
    {
        const auto& c = GetContainer();
        auto it = c.begin();
        for (; it != c.end(); ++it)
        {
            FbtsTag q;
            (*it)->PeekPacketTag(q);
            if (q.kind == kind)
            {
                break;
            }
        }
        return it;
    }

    bool replace{false};
    long nReplaced{0};
    uint32_t limit{0};     // bytes, per class if perClass is set
    uint32_t bytes[2]{0, 0}; // waiting bytes: production, telemetry

    bool Enqueue(Ptr<Packet> p) override
    {
        FbtsTag tag;
        p->PeekPacketTag(tag);
        const auto& c = GetContainer();
        if (cbs)
        {
            Accrue();
        }
        if (replace && tag.kind == 1)
        {
            for (auto it = c.begin(); it != c.end(); ++it)
            {
                FbtsTag q;
                (*it)->PeekPacketTag(q);
                if (q.kind == 1 && q.dev == tag.dev)
                {
                    auto next = std::next(it);
                    bytes[1] -= DoDequeue(it)->GetSize();
                    bytes[1] += p->GetSize();
                    nReplaced++;
                    return DoEnqueue(next, p);
                }
            }
        }
        uint32_t used = perClass ? bytes[tag.kind] : bytes[0] + bytes[1];
        if (used + p->GetSize() > limit)
        {
            DropBeforeEnqueue(p);
            return false;
        }
        auto pos = c.end();
        if (prio && tag.kind == 0)
        {
            for (pos = c.begin(); pos != c.end(); ++pos)
            {
                FbtsTag q;
                (*pos)->PeekPacketTag(q);
                if (q.kind == 1)
                {
                    break;
                }
            }
        }
        if (telFirst && tag.kind == 1)
        {
            pos = First(0);
        }
        bytes[tag.kind] += p->GetSize();
        return DoEnqueue(pos, p);
    }

    Ptr<Packet> Dequeue() override
    {
        if (cbs)
        {
            Accrue();
            bool tel = PickTelemetry();
            Ptr<Packet> q = DoDequeue(First(tel ? 1 : 0));
            if (q)
            {
                FbtsTag t;
                q->PeekPacketTag(t);
                bytes[t.kind] -= q->GetSize();
                if (t.kind == 1)
                {
                    credit -= 8.0 * q->GetSize();
                }
            }
            return q;
        }
        Ptr<Packet> p = DoDequeue(GetContainer().begin());
        if (p)
        {
            FbtsTag tag;
            p->PeekPacketTag(tag);
            bytes[tag.kind] -= p->GetSize();
        }
        return p;
    }

    Ptr<Packet> Remove() override
    {
        return Dequeue();
    }

    Ptr<const Packet> Peek() const override
    {
        return DoPeek(cbs ? First(PickTelemetry() ? 1 : 0) : GetContainer().begin());
    }
};

NS_OBJECT_ENSURE_REGISTERED(ClassQueue);

// ---------------------------------------------------------------------------
// The simulation. Every rule below follows docs/FLUID_MAPPING.md (row numbers
// in brackets); the fluid engine in fbts-repo (b88a572 + patch 0003) is the
// reference.
// ---------------------------------------------------------------------------
enum Condition
{
    IN_BAND = 0,
    LOAD_ONLY = 1,
    FREE_OOB = 2,
    LATE_ONLY = 3,
    PROBE_ONLY = 4
};

struct DirLink
{
    Ptr<PointToPointNetDevice> txDev; // sender side
    double cap{0};                    // bit/s
    double prop{0};                   // s
    bool backbone{false};
};

struct Sample
{
    int dev;
    double tgen;
    double x[4];
    std::vector<std::pair<int, double>> linkObs; // directed link id, delay (s)
};

struct Pair
{
    double dt;
    double x0[4];
    double x1[4];
};

struct TwinDeviceState
{
    double tsLast{0};   // timestamp of the newest applied sample (0 = none) [22]
    double xLast[4]{0, 0, 0, 0};
    double muHat[4]{0, 0, 0, 0};
    double thetaHat{1.0};
    std::deque<Pair> pairs;
    long refitCtr{0};
};

class FbtsSim
{
  public:
    std::string scenarioFile;
    double scale{1.0};
    double tau{2.0};
    Condition cond{IN_BAND};
    uint32_t seed{7};
    uint32_t prodPkt{1500};
    double simTime{30.0};
    double warmup{10.0};
    std::string outFile{"runs.csv"};
    // frozen routing (IN_FZ, FREE_FZ): fbts/simulator.py:225-231
    bool frozen{false};
    std::string splitIn;  // per-device split to freeze at
    std::string splitOut; // write the split at the end of warm-up here
    // robustness studies, off by default
    bool infofree{false};
    double anchorT{0.0};
    std::string queue{"droptail"};
    bool replace{false};
    // model 2 and its studies
    int model{1};
    bool rndPhase{false};
    bool intObs{false};
    bool symLoad{false};
    std::string outFile2;
    std::vector<double> taus; // per tier; empty = --tau for all
    std::string tausText;
    std::string estimator{"prior"};
    bool oracle{false};
    std::string trigger; // err or aoi
    double trigThr{0};
    double load{1.0};
    double payloadDiv{1.0};
    std::string paramText;
    double cbsShare{-1}; // tests only: reserved share of every link
    bool selftest{false};
    long m_stN{0}, m_stBad{0};

    void Run();

  private:
    static constexpr int TICKS_PER_EPOCH = 10; // 10 ms step, 100 ms epoch [26]
    Scenario m_sc;
    NodeContainer m_nodes; // routers then devices
    int m_R{0};
    int m_N{0};

    std::map<std::pair<int, int>, int> m_dirId;
    std::vector<DirLink> m_dir;
    std::vector<int> m_accessLink; // per device: its uplink

    std::vector<std::vector<int>> m_prodPath[2]; // node sequences
    std::vector<std::vector<int>> m_prodLinks[2]; // backbone directed link ids
    std::vector<std::vector<int>> m_telPath;
    std::vector<int> m_telLinks; // backbone link edge -> twin

    // true state
    std::vector<std::array<double, 4>> m_x, m_mu;
    // production
    std::vector<bool> m_on;
    std::vector<double> m_onEnd;
    std::vector<Ptr<UniformRandomVariable>> m_trf; // one stream per device [24]
    // routing
    std::vector<double> m_f, m_u;
    std::vector<int> m_choice;
    std::vector<double> m_ew; // controller smoothing of link estimates [17]
    bool m_ewInit{false};
    // twin
    std::vector<TwinDeviceState> m_twin;
    std::vector<double> m_est, m_estT; // global link twin [16]
    bool m_anyDelivered{false};
    std::vector<Sample> m_samples;
    // sampling credit [12]
    double m_pending{0};
    long m_tick{0};

    Ptr<NormalRandomVariable> m_ouNoise, m_init;

    // epoch accumulators
    double m_eSentB{0}, m_eDropB{0}, m_eDelaySum{0}, m_eVdSum{0};
    long m_eDeliv{0}, m_eVdN{0};
    std::vector<double> m_eTierSent, m_eTierDrop, m_eDevDelaySum;
    std::vector<long> m_eDevDeliv;
    // run totals after warm-up
    long m_epochs{0};
    double m_Jsum{0}, m_Dsum{0}, m_DpktSum{0}, m_Lsum{0}, m_Fsum{0}, m_ageSum{0};
    long m_Dn{0};
    std::vector<double> m_FsumTier, m_tierSent, m_tierDrop;
    std::vector<long> m_ageViol, m_ageN, m_late, m_lateN;
    long m_telGen{0}, m_telDrop{0}, m_telDropAcc{0}, m_telArrAll{0};
    double m_telDelayAll{0};
    std::vector<double> m_accessTxBytes;

    double P(const std::string& k, double d) const
    {
        return m_sc.Param(k, d);
    }

    bool PerClass() const
    {
        return queue == "prio" || queue == "tel" || queue == "cbs";
    }

    void Build();
    void Install();
    void Receive(Ptr<NetDevice> dev,
                 Ptr<const Packet> p,
                 uint16_t proto,
                 const Address& from,
                 const Address& to,
                 NetDevice::PacketType type);
    bool SendFrom(int node, Ptr<Packet> p, const FbtsTag& tag, const std::vector<int>& path);
    void OnDrop(Ptr<const Packet> p);

    void OnOffSwitch(int i);
    void NextProd(int i);
    void Tick();
    void GenSample(int i);
    void DeliverToTwin(uint32_t sid, double tarr, bool withLinks);
    double LinkDelayNow(int id) const;
    double ProdBacklog(int id) const; // bytes that production waits behind
    std::vector<Ptr<ClassQueue>> m_cq; // per directed link, empty with drop-tail queues
    std::array<double, 4> TwinEstimate(int i, double t) const;
    void Epoch(double t);

    // ---- model 2
    bool InBand() const
    {
        return cond == IN_BAND || cond == LATE_ONLY || cond == PROBE_ONLY;
    }

    double TauOf(int i) const
    {
        return taus.empty() ? tau : taus[m_sc.devices[i].tier];
    }

    struct HopRec // what a production packet has measured so far
    {
        double enq{0};  // when it joined the queue it is in
        double tEdge{0}; // when it left the access link
        double ahead{0}; // self-check: time to send the bytes found in the queue
        uint8_t n{0};
        double w[16];
    };

    std::vector<HopRec> m_rec;
    std::vector<uint32_t> m_recFree;
    std::vector<std::vector<double>> m_tabSum; // per router and directed link
    std::vector<std::vector<int>> m_tabCnt;
    std::vector<std::vector<int>> m_tabIds;
    std::vector<double> m_telPropDev;
    std::vector<bool> m_busy;
    std::vector<double> m_pendTier;
    void Attach(uint32_t sid, int router);
    void SampleEvent(int i);
    void Shadow(uint32_t sid, int hop);
    void ShadowArrive(uint32_t sid, int hop);
    void Read10(double t);
    void WriteRow2();
    // packets generated after warm-up
    std::vector<std::vector<float>> m2_delay; // delivered, per tier
    std::vector<long> m2_lostAcc, m2_lostBb, m2_late;
    double m2_dAcc{0};
    double m2_genBytes{0};
    std::vector<long> m2_gen, m2_arr;
    std::vector<double> m2_dSum; // telemetry delay per tier, whole run
    // readings every 10 ms after warm-up
    long m2_n{0};
    double m2_F{0}, m2_skill{0}, m2_age{0};
    std::vector<double> m2_Fk, m2_skillK, m2_ageK;
    std::vector<long> m2_ageVio, m2_fVio, m2_slow, m2_cnt;
    std::vector<std::vector<long>> m2_ageHist;
    std::vector<long> m2_run, m2_longest;
    void WriteRow();
};

void
FbtsSim::Build()
{
    m_sc = LoadScenario(scenarioFile);
    {
        std::istringstream ps(paramText);
        std::string kv;
        while (std::getline(ps, kv, ','))
        {
            auto eq = kv.find('=');
            NS_ABORT_MSG_IF(eq == std::string::npos || !m_sc.params.count(kv.substr(0, eq)),
                            "--param needs key=value with a key of the scenario: " << kv);
            m_sc.params[kv.substr(0, eq)] = std::stod(kv.substr(eq + 1));
        }
    }
    for (auto& d : m_sc.devices)
    {
        d.meanRateS1 *= load; // capacities stay as they are
    }
    NS_ABORT_MSG_IF(!taus.empty() && taus.size() != m_sc.tiers.size(), "--taus needs one rate per tier");
    m_R = m_sc.routers;
    m_N = int(m_sc.devices.size());
    m_nodes.Create(m_R + m_N);

    PointToPointHelper p2p;
    p2p.SetDeviceAttribute("Mtu", UintegerValue(9000)); // a sample is one packet
    uint32_t maxPayload = 0;
    for (auto& t : m_sc.tiers)
    {
        maxPayload = std::max(maxPayload, t.payload);
    }
    // smaller samples keep the buffers of the full-size samples, in bytes
    for (auto& t : m_sc.tiers)
    {
        t.payload = uint32_t(std::llround(t.payload / payloadDiv));
    }
    // buffer = max(C x 50 ms, 8 x largest payload) on every queue [6]
    double bufS = P("buffer_ms", 50.0) / 1000.0;
    double bufPkts = P("buffer_tel_pkts", 8.0);

    auto addLink = [&](int a, int b, double cap, double prop, bool bb) {
        p2p.SetDeviceAttribute("DataRate", DataRateValue(DataRate(uint64_t(std::llround(cap)))));
        p2p.SetChannelAttribute("Delay", TimeValue(Seconds(prop)));
        NetDeviceContainer d = p2p.Install(m_nodes.Get(a), m_nodes.Get(b));
        uint32_t buf = uint32_t(std::max(bufS * cap / 8.0, bufPkts * maxPayload));
        for (int k = 0; k < 2; ++k)
        {
            auto dev = DynamicCast<PointToPointNetDevice>(d.Get(k));
            if (queue != "droptail")
            {
                auto cq = CreateObject<ClassQueue>();
                cq->prio = queue == "prio" || queue == "prio_shared";
                cq->telFirst = queue == "tel" || queue == "tel_shared";
                cq->cbs = queue == "cbs" || queue == "cbs_shared";
                cq->perClass = PerClass();
                cq->replace = replace;
                cq->limit = buf;
                dev->SetQueue(cq);
                m_cq.push_back(cq);
            }
            // with a buffer per class, ClassQueue enforces the limit of each class itself
            dev->GetQueue()->SetMaxSize(
                QueueSize(QueueSizeUnit::BYTES, PerClass() ? 2 * buf : buf));
            dev->GetQueue()->TraceConnectWithoutContext("Drop",
                                                        MakeCallback(&FbtsSim::OnDrop, this));
            int from = k == 0 ? a : b;
            int to = k == 0 ? b : a;
            DirLink dl;
            dl.txDev = dev;
            dl.cap = cap;
            dl.prop = prop;
            dl.backbone = bb;
            m_dirId[{from, to}] = int(m_dir.size());
            m_dir.push_back(dl);
        }
    };
    for (auto& l : m_sc.links)
    {
        addLink(l.a, l.b, l.capS1 * scale, l.prop, true);
    }
    m_accessLink.resize(m_N);
    for (int i = 0; i < m_N; ++i)
    {
        auto& d = m_sc.devices[i];
        addLink(m_R + i, d.edge, d.accessCapS1 * scale, d.accessProp, false);
        m_accessLink[i] = m_dirId[{m_R + i, d.edge}];
    }
    for (uint32_t n = 0; n < m_nodes.GetN(); ++n)
    {
        m_nodes.Get(n)->RegisterProtocolHandler(MakeCallback(&FbtsSim::Receive, this),
                                                0x0800,
                                                nullptr,
                                                false);
    }

    for (int j = 0; j < 2; ++j)
    {
        m_prodPath[j].resize(m_N);
        m_prodLinks[j].resize(m_N);
    }
    m_telPath.resize(m_N);
    m_telLinks.resize(m_N);
    for (int i = 0; i < m_N; ++i)
    {
        auto& d = m_sc.devices[i];
        for (int j = 0; j < 2; ++j)
        {
            std::vector<int> p{m_R + i};
            for (int r : d.paths[j])
            {
                p.push_back(r);
            }
            for (size_t h = 0; h + 1 < p.size(); ++h)
            {
                NS_ABORT_MSG_IF(!m_dirId.count({p[h], p[h + 1]}),
                                "device " << d.id << " path " << j << " uses a missing link "
                                          << p[h] << "-" << p[h + 1]);
                if (h > 0)
                {
                    m_prodLinks[j][i].push_back(m_dirId[{p[h], p[h + 1]}]);
                }
            }
            m_prodPath[j][i] = p;
        }
        int tw = m_sc.twinOf[d.edge];
        // telemetry: device -> edge router -> twin router [11]
        if (m_sc.telPath.count(d.edge))
        {
            const auto& tp = m_sc.telPath[d.edge];
            NS_ABORT_MSG_IF(tp.front() != d.edge || tp.back() != tw, "TELPATH must run edge..twin");
            m_telPath[i] = {m_R + i};
            m_telPath[i].insert(m_telPath[i].end(), tp.begin(), tp.end());
            m_telLinks[i] = tp.size() > 1 ? m_dirId.at({tp[0], tp[1]}) : -1;
        }
        else
        {
            m_telPath[i] = {m_R + i, d.edge, tw};
            NS_ABORT_MSG_IF(!m_dirId.count({d.edge, tw}),
                            "twin router " << tw << " is not adjacent to edge " << d.edge);
            m_telLinks[i] = m_dirId[{d.edge, tw}];
        }
        double prop = 0;
        for (size_t h = 0; h + 1 < m_telPath[i].size(); ++h)
        {
            prop += m_dir[m_dirId.at({m_telPath[i][h], m_telPath[i][h + 1]})].prop;
        }
        m_telPropDev.push_back(prop);
    }
    if (queue == "cbs" || queue == "cbs_shared")
    {
        // reserved rate = min(1.2 x telemetry demand, (1 - 0.425) C) on every link
        std::vector<double> dem(m_dir.size(), 0.0);
        for (int i = 0; i < m_N; ++i)
        {
            for (size_t h = 0; h + 1 < m_telPath[i].size(); ++h)
            {
                dem[m_dirId.at({m_telPath[i][h], m_telPath[i][h + 1]})] +=
                    8.0 * TauOf(i) * m_sc.tiers[m_sc.devices[i].tier].payload;
            }
        }
        for (size_t k = 0; k < m_dir.size(); ++k)
        {
            m_cq[k]->idle = cbsShare >= 0 ? cbsShare * m_dir[k].cap
                                          : std::min(1.2 * dem[k], (1 - 0.425) * m_dir[k].cap);
        }
    }
}

void
FbtsSim::Install()
{
    // Common random numbers [24]: streams that no condition-dependent code draws from.
    RngSeedManager::SetSeed(seed);
    RngSeedManager::SetRun(1);
    int64_t stream = 0;
    m_ouNoise = CreateObject<NormalRandomVariable>();
    m_ouNoise->SetAttribute("Mean", DoubleValue(0));
    m_ouNoise->SetAttribute("Variance", DoubleValue(1));
    m_ouNoise->SetStream(stream++);
    m_init = CreateObject<NormalRandomVariable>();
    m_init->SetAttribute("Mean", DoubleValue(0));
    m_init->SetAttribute("Variance", DoubleValue(1));
    m_init->SetStream(stream++);
    m_trf.resize(m_N);
    for (int i = 0; i < m_N; ++i)
    {
        m_trf[i] = CreateObject<UniformRandomVariable>();
        m_trf[i]->SetStream(stream++);
    }

    int T = int(m_sc.tiers.size());
    m_eTierSent.assign(T, 0);
    m_eTierDrop.assign(T, 0);
    m_FsumTier.assign(T, 0);
    m_ageViol.assign(T, 0);
    m_ageN.assign(T, 0);
    m_late.assign(T, 0);
    m_lateN.assign(T, 0);
    m_tierSent.assign(T, 0);
    m_tierDrop.assign(T, 0);
    m_eDevDelaySum.assign(m_N, 0);
    m_eDevDeliv.assign(m_N, 0);
    m_accessTxBytes.assign(m_N, 0);
    m_tabSum.assign(m_R, std::vector<double>(m_dir.size(), 0.0));
    m_tabCnt.assign(m_R, std::vector<int>(m_dir.size(), 0));
    m_tabIds.assign(m_R, {});
    m_busy.assign(m_N, false);
    m_pendTier.assign(T, 0);
    m2_delay.assign(T, {});
    m2_lostAcc.assign(T, 0);
    m2_lostBb.assign(T, 0);
    m2_late.assign(T, 0);
    m2_gen.assign(T, 0);
    m2_arr.assign(T, 0);
    m2_dSum.assign(T, 0);
    m2_Fk.assign(T, 0);
    m2_skillK.assign(T, 0);
    m2_ageK.assign(T, 0);
    m2_ageVio.assign(T, 0);
    m2_fVio.assign(T, 0);
    m2_slow.assign(T, 0);
    m2_cnt.assign(T, 0);
    m2_ageHist.assign(T, std::vector<long>(size_t(simTime * 100) + 2, 0));
    m2_run.assign(m_N, 0);
    m2_longest.assign(m_N, 0);
    if (rndPhase && trigger.empty())
    {
        // its own stream, after the streams of model 1
        auto ph = CreateObject<UniformRandomVariable>();
        ph->SetStream(stream++);
        for (int i = 0; i < m_N; ++i)
        {
            double u = ph->GetValue(); // drawn for every device at any rate
            if (TauOf(i) > 0)
            {
                Simulator::Schedule(Seconds(u / TauOf(i)), &FbtsSim::SampleEvent, this, i);
            }
        }
    }

    // true state: mu ~ anchor + N(0, mu_sd), x0 = mu + N(0, x0_sd), per seed [14]
    double anchor = P("mu_anchor", 3.0), muSd = P("mu_sd", 1.0), x0Sd = P("x0_sd", 0.5);
    m_x.resize(m_N);
    m_mu.resize(m_N);
    for (int i = 0; i < m_N; ++i)
    {
        for (int k = 0; k < 4; ++k)
        {
            m_mu[i][k] = anchor + muSd * m_init->GetValue();
        }
    }
    for (int i = 0; i < m_N; ++i)
    {
        for (int k = 0; k < 4; ++k)
        {
            m_x[i][k] = m_mu[i][k] + x0Sd * m_init->GetValue();
        }
    }
    // twin cold start: x_hat = x0 + N(0, 0.3), mu_hat = x_hat,
    // theta_hat = 0.5 theta, timestamp 0 [14]
    double csSd = P("coldstart_sd", 0.3), csTh = P("coldstart_theta_factor", 0.5);
    m_twin.resize(m_N);
    for (int i = 0; i < m_N; ++i)
    {
        auto& tw = m_twin[i];
        for (int k = 0; k < 4; ++k)
        {
            tw.xLast[k] = m_x[i][k] + csSd * m_init->GetValue();
            tw.muHat[k] = tw.xLast[k];
        }
        tw.thetaHat = csTh * m_sc.tiers[m_sc.devices[i].tier].theta;
        tw.tsLast = 0;
    }
    // global link twin starts at the propagation prior [16]
    double prior = P("tel_prop_s", 0.002);
    m_est.assign(m_dir.size(), prior);
    m_estT.assign(m_dir.size(), 0.0);

    // routing: u_i = (i mod 97)/97, f0 from scenario (0.5), primary until the
    // twin has a sample [10, 17]
    int mod = int(P("tiebreak_mod", 97));
    m_f.resize(m_N);
    m_u.resize(m_N);
    m_choice.assign(m_N, 0);
    for (int i = 0; i < m_N; ++i)
    {
        m_f[i] = m_sc.devices[i].f0;
        m_u[i] = double(i % mod) / double(mod);
    }
    if (frozen)
    {
        std::ifstream si(splitIn);
        for (int i = 0; i < m_N; ++i)
        {
            NS_ABORT_MSG_IF(!(si >> m_f[i]), "--splitIn needs one split per device");
        }
    }

    // production: Pareto ON/OFF; start ON with p = 0.5; first sojourn a full draw [7]
    double xm = P("onoff_xm_s", 0.12), shape = P("pareto_shape", 1.5);
    m_on.assign(m_N, false);
    m_onEnd.assign(m_N, 0);
    for (int i = 0; i < m_N; ++i)
    {
        bool on = m_trf[i]->GetValue() < 0.5;
        double first = xm / std::pow(std::max(m_trf[i]->GetValue(), 1e-12), 1.0 / shape);
        m_on[i] = on;
        m_onEnd[i] = first;
        if (on)
        {
            double peak = 2.0 * m_sc.devices[i].meanRateS1 * scale;
            double gap = -std::log(std::max(m_trf[i]->GetValue(), 1e-300)) * prodPkt / peak;
            if (gap < first)
            {
                Simulator::Schedule(Seconds(gap), &FbtsSim::NextProd, this, i);
            }
        }
        Simulator::Schedule(Seconds(first), &FbtsSim::OnOffSwitch, this, i);
    }
    Simulator::Schedule(MilliSeconds(10), &FbtsSim::Tick, this);
}

void
FbtsSim::OnOffSwitch(int i)
{
    double xm = P("onoff_xm_s", 0.12), shape = P("pareto_shape", 1.5);
    double dur = xm / std::pow(std::max(m_trf[i]->GetValue(), 1e-12), 1.0 / shape);
    double now = Simulator::Now().GetSeconds();
    m_on[i] = !m_on[i];
    if (m_on[i])
    {
        m_onEnd[i] = now + dur;
        // Poisson packet arrivals at the peak rate while ON [8]
        double peak = 2.0 * m_sc.devices[i].meanRateS1 * scale;
        double gap = -std::log(std::max(m_trf[i]->GetValue(), 1e-300)) * prodPkt / peak;
        if (now + gap < m_onEnd[i])
        {
            Simulator::Schedule(Seconds(gap), &FbtsSim::NextProd, this, i);
        }
    }
    Simulator::Schedule(Seconds(dur), &FbtsSim::OnOffSwitch, this, i);
}

void
FbtsSim::NextProd(int i)
{
    double now = Simulator::Now().GetSeconds();
    auto& d = m_sc.devices[i];
    int j = m_choice[i]; // whole flow on the path chosen at the last epoch [9]
    FbtsTag tag;
    tag.kind = 0;
    tag.dev = uint16_t(i);
    tag.path = uint8_t(j);
    tag.hop = 0;
    tag.genNs = uint64_t(Simulator::Now().GetNanoSeconds());
    if (model == 2)
    {
        if (m_recFree.empty())
        {
            m_recFree.push_back(uint32_t(m_rec.size()));
            m_rec.emplace_back();
        }
        tag.sample = m_recFree.back();
        m_recFree.pop_back();
        m_rec[tag.sample].n = 0;
    }
    Ptr<Packet> p = Create<Packet>(prodPkt - 2); // + 2-byte PPP header on the wire
    m_eSentB += prodPkt;
    m_eTierSent[d.tier] += prodPkt;
    SendFrom(m_R + i, p, tag, m_prodPath[j][i]);
    double peak = 2.0 * d.meanRateS1 * scale;
    double gap = -std::log(std::max(m_trf[i]->GetValue(), 1e-300)) * prodPkt / peak;
    if (now + gap < m_onEnd[i])
    {
        Simulator::Schedule(Seconds(gap), &FbtsSim::NextProd, this, i);
    }
}

double
FbtsSim::ProdBacklog(int id) const
{
    if (!m_cq.empty() && m_cq[id]->prio)
    {
        return m_cq[id]->bytes[0];
    }
    return m_dir[id].txDev->GetQueue()->GetNBytes();
}

double
FbtsSim::LinkDelayNow(int id) const
{
    // queueing + propagation, as fbts/network.py:153
    const auto& dl = m_dir[id];
    if (!m_cq.empty() && m_cq[id]->cbs)
    {
        // production drains beside the reserved rate while telemetry waits
        double c = dl.cap - (m_cq[id]->bytes[1] > 0 ? m_cq[id]->idle : 0.0);
        return m_cq[id]->bytes[0] * 8.0 / c + dl.prop;
    }
    return ProdBacklog(id) * 8.0 / dl.cap + dl.prop;
}

void
FbtsSim::Tick()
{
    // One 10 ms step, in the engine's order: state, sampling, network/delay
    // readout, twin decay, then the epoch end [26]
    m_tick++;
    double t = Simulator::Now().GetSeconds();
    double dt = P("ou_dt", 0.01);
    // OU state, Euler step [27]
    for (int i = 0; i < m_N; ++i)
    {
        auto& tr = m_sc.tiers[m_sc.devices[i].tier];
        double sq = tr.sigma * std::sqrt(dt);
        for (int k = 0; k < 4; ++k)
        {
            m_x[i][k] += tr.theta * (m_mu[i][k] - m_x[i][k]) * dt + sq * m_ouNoise->GetValue();
        }
    }
    // synchronous periodic sampling, same credit arithmetic as the engine [12]
    if (!trigger.empty())
    {
        // event-triggered: at most one sample in flight, and the sender knows at once
        // when its sample has arrived or was lost, which favours this baseline
        for (int i = 0; i < m_N; ++i)
        {
            double v = t - m_twin[i].tsLast;
            if (trigger == "err")
            {
                auto xh = TwinEstimate(i, t);
                v = 0;
                for (int k = 0; k < 4; ++k)
                {
                    v += (m_x[i][k] - xh[k]) * (m_x[i][k] - xh[k]);
                }
                v = std::sqrt(v);
            }
            if (v > trigThr && !m_busy[i])
            {
                GenSample(i);
            }
        }
    }
    else if (!taus.empty() && !rndPhase)
    {
        for (size_t k = 0; k < taus.size(); ++k)
        {
            m_pendTier[k] += taus[k] * dt;
        }
        for (int i = 0; i < m_N; ++i)
        {
            if (m_pendTier[m_sc.devices[i].tier] >= 1.0)
            {
                GenSample(i);
            }
        }
        for (auto& q : m_pendTier)
        {
            q -= q >= 1.0 ? 1.0 : 0.0;
        }
    }
    else if (!rndPhase)
    {
        m_pending += tau * dt;
    }
    if (m_pending >= 1.0)
    {
        m_pending -= 1.0;
        for (int i = 0; i < m_N; ++i)
        {
            GenSample(i);
        }
    }
    // D-bar: mean over devices of access backlog / C_a + sum over the current
    // path of (queue / C + prop) [18]
    double vd = 0;
    for (int i = 0; i < m_N; ++i)
    {
        const auto& al = m_dir[m_accessLink[i]];
        double v = ProdBacklog(m_accessLink[i]) * 8.0 / al.cap;
        for (int id : m_prodLinks[m_choice[i]][i])
        {
            v += LinkDelayNow(id);
        }
        vd += v;
    }
    m_eVdSum += vd / m_N;
    m_eVdN++;
    // prior estimator: every step, all links decay toward propagation [16]
    double w = P("link_prior_decay", 0.005), prior = P("tel_prop_s", 0.002);
    if (estimator == "mean")
    {
        // decay toward the mean of the links observed in the last 2 s
        double sum = 0;
        int n = 0;
        for (size_t k = 0; k < m_est.size(); ++k)
        {
            if (m_estT[k] > 0 && t - m_estT[k] < 2.0)
            {
                sum += m_est[k];
                n++;
            }
        }
        w = n ? w : 0.0;
        prior = n ? sum / n : prior;
    }
    if (estimator == "hold")
    {
        w = 0;
    }
    for (size_t k = 0; k < m_est.size(); ++k)
    {
        m_est[k] = (1 - w) * m_est[k] + w * prior;
    }
    if (model == 2 && t > warmup + 1e-9)
    {
        Read10(t);
    }
    if (m_tick % TICKS_PER_EPOCH == 0)
    {
        Epoch(t);
    }
    if (t + 0.01 <= simTime + 1e-9)
    {
        Simulator::Schedule(MilliSeconds(10), &FbtsSim::Tick, this);
    }
}

void
FbtsSim::GenSample(int i)
{
    double now = Simulator::Now().GetSeconds();
    auto& d = m_sc.devices[i];
    Sample s;
    s.dev = i;
    s.tgen = now;
    for (int k = 0; k < 4; ++k)
    {
        s.x[k] = m_x[i][k];
    }
    // link observations: telemetry link and the current production path,
    // read at generation [13]
    std::vector<int> ids;
    if (!intObs)
    {
        if (m_telLinks[i] >= 0)
        {
            ids.push_back(m_telLinks[i]);
        }
        for (int id : m_prodLinks[m_choice[i]][i])
        {
            ids.push_back(id);
        }
    }
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    for (int id : ids)
    {
        s.linkObs.push_back({id, LinkDelayNow(id)});
    }
    uint32_t sid = uint32_t(m_samples.size());
    m_samples.push_back(s);
    if (now > warmup)
    {
        m_telGen++;
        m2_gen[d.tier]++;
        m2_genBytes += m_sc.tiers[d.tier].payload;
    }
    m_busy[i] = true;
    double telProp = P("tel_prop_s", 0.002); // [28]
    if (model == 2)
    {
        telProp = m_telPropDev[i];
    }
    if (intObs && !InBand())
    {
        Attach(sid, d.edge); // these samples pass the edge router without waiting
    }
    if (cond == FREE_OOB)
    {
        Simulator::Schedule(Seconds(telProp), &FbtsSim::DeliverToTwin, this, sid,
                            now + telProp, true);
        return;
    }
    FbtsTag tag;
    tag.kind = 1;
    tag.dev = uint16_t(i);
    tag.path = 2;
    tag.hop = 0;
    tag.genNs = uint64_t(Simulator::Now().GetNanoSeconds());
    tag.sample = sid;
    Ptr<Packet> p = Create<Packet>(cond == PROBE_ONLY ? 0 : m_sc.tiers[d.tier].payload - 2);
    bool accepted = SendFrom(m_R + i, p, tag, m_telPath[i]);
    if (!accepted && now > warmup)
    {
        m_telDropAcc++;
    }
    if (cond == LOAD_ONLY)
    {
        // the twin sees every sample after propagation only; a sample the access
        // queue refused carries no link observations [13]
        Simulator::Schedule(Seconds(telProp), &FbtsSim::DeliverToTwin, this, sid,
                            now + telProp, accepted || symLoad);
    }
}

bool
FbtsSim::SendFrom(int node, Ptr<Packet> p, const FbtsTag& tag, const std::vector<int>& path)
{
    int next = path[tag.hop + 1];
    int id = m_dirId[{node, next}];
    if (model == 2 && tag.kind == 0)
    {
        m_rec[tag.sample].enq = Simulator::Now().GetSeconds();
        m_rec[tag.sample].ahead = m_dir[id].txDev->GetQueue()->GetNBytes() * 8.0 / m_dir[id].cap;
    }
    p->ReplacePacketTag(const_cast<FbtsTag&>(tag));
    auto dev = m_dir[id].txDev;
    bool ok = dev->Send(p, dev->GetBroadcast(), 0x0800);
    if (ok && tag.hop == 0 && Simulator::Now().GetSeconds() >= warmup)
    {
        m_accessTxBytes[tag.dev] += p->GetSize() + 2;
    }
    return ok;
}

void
FbtsSim::Receive(Ptr<NetDevice> dev,
                 Ptr<const Packet> pc,
                 uint16_t proto,
                 const Address& from,
                 const Address& to,
                 NetDevice::PacketType type)
{
    Ptr<Packet> p = pc->Copy();
    FbtsTag tag;
    NS_ABORT_MSG_IF(!p->PeekPacketTag(tag), "packet without FbtsTag");
    const std::vector<int>& path =
        tag.kind == 0 ? m_prodPath[tag.path][tag.dev] : m_telPath[tag.dev];
    tag.hop++;
    int here = path[tag.hop];
    NS_ABORT_MSG_IF(int(dev->GetNode()->GetId()) != here, "forwarding error");
    double now = Simulator::Now().GetSeconds();
    if (model == 2 && tag.kind == 0)
    {
        auto& rec = m_rec[tag.sample];
        if (tag.hop == 1)
        {
            rec.tEdge = now;
        }
        else
        {
            // queueing delay on the link just crossed: total minus transmission and propagation
            const auto& dl = m_dir[m_prodLinks[tag.path][tag.dev][tag.hop - 2]];
            NS_ABORT_MSG_IF(rec.n >= 16, "path too long");
            rec.w[rec.n++] =
                std::max(now - rec.enq - (p->GetSize() + 2) * 8.0 / dl.cap - dl.prop, 0.0);
            if (selftest)
            {
                // FIFO: the wait is the bytes ahead plus the rest of the packet in transmission
                double rest = rec.w[rec.n - 1] - rec.ahead;
                m_stN++;
                m_stBad += rest < -1e-6 || rest > 9000 * 8.0 / dl.cap + 1e-6;
            }
        }
    }
    if (intObs && tag.kind == 1 && tag.hop == 1 && InBand())
    {
        Attach(tag.sample, here);
    }
    if (size_t(tag.hop) + 1 == path.size())
    {
        double gen = tag.genNs * 1e-9;
        if (model == 2 && tag.kind == 0)
        {
            auto& rec = m_rec[tag.sample];
            for (int k = 0; intObs && k < rec.n; ++k)
            {
                int id = m_prodLinks[tag.path][tag.dev][k];
                if (m_tabCnt[here][id]++ == 0)
                {
                    m_tabIds[here].push_back(id);
                }
                m_tabSum[here][id] += rec.w[k] + m_dir[id].prop;
            }
            if (gen > warmup)
            {
                int k = m_sc.devices[tag.dev].tier;
                m2_delay[k].push_back(float(now - gen));
                m2_dAcc += rec.tEdge - gen;
                m2_late[k] += now - gen > m_sc.tiers[k].dmax;
            }
            m_recFree.push_back(tag.sample);
        }
        if (tag.kind == 0)
        {
            m_eDelaySum += now - gen;
            m_eDeliv++;
            m_eDevDelaySum[tag.dev] += now - gen;
            m_eDevDeliv[tag.dev]++;
        }
        else
        {
            // kappa uses every delivered IN sample, warm-up included [29]
            m_telArrAll++;
            m_telDelayAll += now - gen;
            m2_arr[m_sc.devices[tag.dev].tier]++;
            m2_dSum[m_sc.devices[tag.dev].tier] += now - gen;
            if (InBand())
            {
                DeliverToTwin(tag.sample, now, true);
            }
        }
        return;
    }
    SendFrom(here, p, tag, path);
}

void
FbtsSim::OnDrop(Ptr<const Packet> p)
{
    FbtsTag tag;
    if (!p->PeekPacketTag(tag))
    {
        return;
    }
    if (tag.kind == 0)
    {
        // L = dropped / offered production bytes within the epoch [18]
        m_eDropB += p->GetSize() + 2;
        m_eTierDrop[m_sc.devices[tag.dev].tier] += p->GetSize() + 2;
        if (model == 2)
        {
            if (tag.genNs * 1e-9 > warmup)
            {
                (tag.hop == 0 ? m2_lostAcc : m2_lostBb)[m_sc.devices[tag.dev].tier]++;
            }
            m_recFree.push_back(tag.sample);
        }
        return;
    }
    if (cond == LATE_ONLY)
    {
        Shadow(tag.sample, tag.hop);
    }
    else if (InBand())
    {
        m_busy[tag.dev] = false; // the sender learns of the loss at once
    }
    if (Simulator::Now().GetSeconds() > warmup)
    {
        m_telDrop++; // whole sample lost (access or backbone) [23]
    }
}

void
FbtsSim::DeliverToTwin(uint32_t sid, double tarr, bool withLinks)
{
    const Sample& s = m_samples[sid];
    auto& tw = m_twin[s.dev];
    m_anyDelivered = true;
    m_busy[s.dev] = false;
    // link observations land now, EWMA with a 0.5 s time constant [16]
    if (withLinks)
    {
        double tc = P("link_obs_tc_s", 0.5);
        for (auto& o : s.linkObs)
        {
            double a = 1.0 - std::exp(-std::max(tarr - m_estT[o.first], 1e-6) / tc);
            m_est[o.first] = (1 - a) * m_est[o.first] + a * o.second;
            m_estT[o.first] = tarr;
        }
    }
    if (model == 2 && s.tgen <= tw.tsLast)
    {
        return; // the twin already has a newer state of this device
    }
    // online method-of-moments fit on consecutive samples [15]
    if (tw.tsLast > 0)
    {
        double dtau = s.tgen - tw.tsLast;
        if (dtau > 1e-3)
        {
            Pair pr;
            pr.dt = dtau;
            for (int k = 0; k < 4; ++k)
            {
                pr.x0[k] = tw.xLast[k];
                pr.x1[k] = s.x[k];
            }
            tw.pairs.push_back(pr);
            if (tw.pairs.size() > size_t(P("mom_window", 60)))
            {
                tw.pairs.pop_front();
            }
            tw.refitCtr++;
            long every = long(P("mom_refit_every", 8));
            if ((tw.refitCtr % every == 0 || long(tw.pairs.size()) == every) &&
                long(tw.pairs.size()) >= every)
            {
                double mu[4];
                double dtm = 0;
                size_t n = tw.pairs.size();
                for (int k = 0; k < 4; ++k)
                {
                    double m0 = 0, m1 = 0;
                    for (auto& q : tw.pairs)
                    {
                        m0 += q.x0[k];
                        m1 += q.x1[k];
                    }
                    mu[k] = 0.5 * (m0 / n + m1 / n);
                }
                double num = 0, den = 1e-9;
                for (auto& q : tw.pairs)
                {
                    for (int k = 0; k < 4; ++k)
                    {
                        num += (q.x1[k] - mu[k]) * (q.x0[k] - mu[k]);
                        den += (q.x0[k] - mu[k]) * (q.x0[k] - mu[k]);
                    }
                    dtm += q.dt;
                }
                dtm /= n;
                double phi = std::clamp(num / den, 0.05, 0.999);
                for (int k = 0; k < 4; ++k)
                {
                    tw.muHat[k] = mu[k];
                }
                tw.thetaHat = -std::log(phi) / std::max(dtm, 1e-3);
            }
        }
    }
    // accept the sample, in arrival order as the engine does
    for (int k = 0; k < 4; ++k)
    {
        tw.xLast[k] = s.x[k];
    }
    tw.tsLast = s.tgen;
}

std::array<double, 4>
FbtsSim::TwinEstimate(int i, double t) const
{
    const auto& tw = m_twin[i];
    double a = std::max(t - tw.tsLast, 0.0);
    double dec = std::exp(-tw.thetaHat * a);
    std::array<double, 4> xh;
    for (int k = 0; k < 4; ++k)
    {
        xh[k] = tw.muHat[k] + dec * (tw.xLast[k] - tw.muHat[k]);
    }
    return xh;
}

void
FbtsSim::Epoch(double t)
{
    int T = int(m_sc.tiers.size());
    // ---- controller (fbts/control.py with patch 0003) [17, 25]
    double sm = P("ctrl_smooth", 0.35);
    if (oracle)
    {
        for (size_t k = 0; k < m_est.size(); ++k)
        {
            m_est[k] = LinkDelayNow(int(k));
        }
    }
    if (!m_ewInit)
    {
        m_ew = m_est;
        m_ewInit = true;
    }
    for (size_t k = 0; k < m_ew.size(); ++k)
    {
        m_ew[k] = (1 - sm) * m_ew[k] + sm * m_est[k];
    }
    if (frozen)
    {
        // the twin is fed and scored but never acts; no back-off either
        for (int i = 0; i < m_N; ++i)
        {
            m_choice[i] = (m_u[i] >= m_f[i]) ? 1 : 0;
        }
    }
    else if (!m_anyDelivered && !infofree && !oracle)
    {
        // no sample yet: keep routing, local back-off on a full access queue
        double bf = P("backoff_frac", 0.8);
        for (int i = 0; i < m_N; ++i)
        {
            auto q = m_dir[m_accessLink[i]].txDev->GetQueue();
            double lim = m_cq.empty() ? q->GetMaxSize().GetValue() : m_cq[m_accessLink[i]]->limit;
            if (double(q->GetNBytes()) / lim > bf)
            {
                m_choice[i] = 1 - m_choice[i];
            }
        }
    }
    else
    {
        double eta = P("eta", 0.1);
        for (int i = 0; i < m_N; ++i)
        {
            double d0 = 1e-9, d1 = 1e-9;
            for (int id : m_prodLinks[0][i])
            {
                d0 += m_ew[id];
            }
            for (int id : m_prodLinks[1][i])
            {
                d1 += m_ew[id];
            }
            double g = (d1 - d0) / (d0 + d1);
            if (anchorT > 0)
            {
                // confidence: freshness of the stalest link of both paths
                double c = 1.0;
                for (int j = 0; j < 2; ++j)
                {
                    for (int id : m_prodLinks[j][i])
                    {
                        c = std::min(c, m_estT[id] > 0 ? std::exp(-(t - m_estT[id]) / anchorT) : 0.0);
                    }
                }
                size_t h0 = m_prodLinks[0][i].size(), h1 = m_prodLinks[1][i].size();
                double fIf = h1 > h0 ? 1.0 : (h1 < h0 ? 0.0 : 0.5);
                g = c * g + (1 - c) * (fIf - m_f[i]);
            }
            m_f[i] = std::clamp(m_f[i] + eta * g, 0.0, 1.0);
            m_choice[i] = (m_u[i] >= m_f[i]) ? 1 : 0;
        }
    }

    if (!splitOut.empty() && std::abs(t - warmup) < 1e-6)
    {
        std::ofstream so(splitOut);
        so.precision(17);
        for (double f : m_f)
        {
            so << f << "\n";
        }
    }

    // ---- measures, after warm-up [18-22]
    if (t > warmup + 1e-9)
    {
        double Dbar = m_eVdN ? m_eVdSum / m_eVdN : 0.0;
        double L = m_eSentB > 0 ? std::min(m_eDropB / m_eSentB, 1.0) : 0.0;
        double payloadSum = 0;
        for (auto& d : m_sc.devices)
        {
            payloadSum += m_sc.tiers[d.tier].payload;
        }
        double Pw = tau * payloadSum + P("p_idle_Bps", 2500.0); // [19]
        double J = P("alpha", 1.0) * Dbar + P("beta", 20.0) * L + P("gamma", 2e-9) * Pw;
        m_Jsum += J;
        m_Lsum += L;
        m_Dsum += Dbar;
        if (m_eDeliv > 0)
        {
            m_DpktSum += m_eDelaySum / m_eDeliv;
            m_Dn++;
        }
        for (int k = 0; k < T; ++k)
        {
            m_tierSent[k] += m_eTierSent[k];
            m_tierDrop[k] += m_eTierDrop[k];
        }
        std::vector<double> num(T, 0), den(T, 0);
        double ageAll = 0;
        for (int i = 0; i < m_N; ++i)
        {
            int k = m_sc.devices[i].tier;
            auto xh = TwinEstimate(i, t);
            for (int c = 0; c < 4; ++c)
            {
                double e = m_x[i][c] - xh[c];
                num[k] += e * e;
                den[k] += m_x[i][c] * m_x[i][c];
            }
            double age = std::max(t - m_twin[i].tsLast, 0.0);
            ageAll += age;
            m_ageN[k]++;
            if (age > m_sc.tiers[k].amax)
            {
                m_ageViol[k]++;
            }
            if (m_eDevDeliv[i] > 0)
            {
                // kit-only measure (not in the engine) [20]
                m_lateN[k]++;
                if (m_eDevDelaySum[i] / m_eDevDeliv[i] > m_sc.tiers[k].dmax)
                {
                    m_late[k]++;
                }
            }
        }
        double numAll = 0, denAll = 0;
        for (int k = 0; k < T; ++k)
        {
            m_FsumTier[k] += den[k] > 0 ? 1 - std::sqrt(num[k]) / std::sqrt(den[k]) : 0;
            numAll += num[k];
            denAll += den[k];
        }
        m_Fsum += denAll > 0 ? 1 - std::sqrt(numAll) / std::sqrt(denAll) : 0;
        m_ageSum += ageAll / m_N;
        m_epochs++;
    }
    m_eSentB = m_eDropB = m_eDelaySum = m_eVdSum = 0;
    m_eDeliv = m_eVdN = 0;
    std::fill(m_eTierSent.begin(), m_eTierSent.end(), 0);
    std::fill(m_eTierDrop.begin(), m_eTierDrop.end(), 0);
    std::fill(m_eDevDelaySum.begin(), m_eDevDelaySum.end(), 0);
    std::fill(m_eDevDeliv.begin(), m_eDevDeliv.end(), 0);
}

void
FbtsSim::Attach(uint32_t sid, int router)
{
    // the mean of what the production packets measured since the last sample passed
    for (int id : m_tabIds[router])
    {
        m_samples[sid].linkObs.push_back({id, m_tabSum[router][id] / m_tabCnt[router][id]});
        m_tabSum[router][id] = 0;
        m_tabCnt[router][id] = 0;
    }
    m_tabIds[router].clear();
}

void
FbtsSim::SampleEvent(int i)
{
    GenSample(i);
    Simulator::Schedule(Seconds(1.0 / TauOf(i)), &FbtsSim::SampleEvent, this, i);
}

void
FbtsSim::Shadow(uint32_t sid, int hop)
{
    // LATE: a dropped sample goes on without taking space. On each link it waits for the
    // bytes that are queued now, then takes its own transmission and propagation time.
    const auto& path = m_telPath[m_samples[sid].dev];
    int id = m_dirId.at({path[hop], path[hop + 1]});
    const auto& dl = m_dir[id];
    double b = dl.txDev->GetQueue()->GetNBytes() +
               m_sc.tiers[m_sc.devices[m_samples[sid].dev].tier].payload;
    Simulator::Schedule(Seconds(b * 8.0 / dl.cap + dl.prop), &FbtsSim::ShadowArrive, this, sid, hop + 1);
}

void
FbtsSim::ShadowArrive(uint32_t sid, int hop)
{
    const auto& path = m_telPath[m_samples[sid].dev];
    if (hop == 1 && intObs)
    {
        Attach(sid, path[1]);
    }
    if (size_t(hop) + 1 < path.size())
    {
        Shadow(sid, hop);
        return;
    }
    double now = Simulator::Now().GetSeconds();
    int k = m_sc.devices[m_samples[sid].dev].tier;
    m_telArrAll++;
    m_telDelayAll += now - m_samples[sid].tgen;
    m2_arr[k]++;
    m2_dSum[k] += now - m_samples[sid].tgen;
    DeliverToTwin(sid, now, true);
}

void
FbtsSim::Read10(double t)
{
    int T = int(m_sc.tiers.size());
    std::vector<double> num(T, 0), den(T, 0), dev(T, 0);
    double ages = 0;
    for (int i = 0; i < m_N; ++i)
    {
        int k = m_sc.devices[i].tier;
        const auto& tr = m_sc.tiers[k];
        auto xh = TwinEstimate(i, t);
        double n1 = 0, d1 = 0;
        for (int c = 0; c < 4; ++c)
        {
            double e = m_x[i][c] - xh[c], z = m_x[i][c] - m_mu[i][c];
            n1 += e * e;
            d1 += m_x[i][c] * m_x[i][c];
            dev[k] += z * z;
        }
        num[k] += n1;
        den[k] += d1;
        m2_fVio[k] += 1 - std::sqrt(n1 / d1) < tr.fmin;
        double age = t - m_twin[i].tsLast;
        ages += age;
        m2_ageK[k] += age;
        m2_ageHist[k][std::min(size_t(std::max(age, 0.0) * 100), m2_ageHist[k].size() - 1)]++;
        if (age > tr.amax)
        {
            m2_ageVio[k]++;
            m2_longest[i] = std::max(m2_longest[i], ++m2_run[i]);
        }
        else
        {
            m2_run[i] = 0;
        }
        double v = ProdBacklog(m_accessLink[i]) * 8.0 / m_dir[m_accessLink[i]].cap;
        for (int id : m_prodLinks[m_choice[i]][i])
        {
            v += LinkDelayNow(id);
        }
        m2_slow[k] += v > tr.dmax; // device-time over the deadline
        m2_cnt[k]++;
    }
    double nA = 0, dA = 0, vA = 0;
    for (int k = 0; k < T; ++k)
    {
        m2_Fk[k] += 1 - std::sqrt(num[k] / den[k]);
        m2_skillK[k] += 1 - std::sqrt(num[k] / dev[k]);
        nA += num[k];
        dA += den[k];
        vA += dev[k];
    }
    m2_F += 1 - std::sqrt(nA / dA);
    m2_skill += 1 - std::sqrt(nA / vA);
    m2_age += ages / m_N;
    m2_n++;
}

static double
Quantile(std::vector<float>& v, double q)
{
    if (v.empty())
    {
        return 0;
    }
    size_t k = std::min(size_t(std::ceil(q * v.size())), v.size()) - 1;
    std::nth_element(v.begin(), v.begin() + k, v.end());
    return v[k];
}

void
FbtsSim::WriteRow2()
{
    int T = int(m_sc.tiers.size());
    std::ostringstream h, o;
    o.precision(10);
    auto put = [&](const std::string& name, auto v) {
        h << (h.tellp() > 0 ? "," : "") << name;
        o << (o.tellp() > 0 ? "," : "") << v;
    };
    const char* cn[] = {"IN", "LOAD", "FREE", "LATE", "PROBE"};
    auto clean = [](std::string x) {
        std::replace(x.begin(), x.end(), ',', ';');
        return x;
    };
    put("scenario", m_sc.name);
    put("scale", scale);
    put("tau", tau);
    put("taus", clean(tausText));
    put("cond", std::string(cn[cond]) + (frozen ? "_FZ" : ""));
    put("seed", seed);
    put("prod_pkt", prodPkt);
    put("policy", oracle ? "oracle" : infofree ? "infofree" : anchorT > 0 ? "anchored" : "default");
    put("anchorT", anchorT);
    put("estimator", estimator);
    put("queue", queue);
    put("replace", int(replace));
    put("trigger", trigger.empty() ? "" : trigger + ":" + std::to_string(trigThr));
    put("phase", rndPhase ? "random" : "sync");
    put("linkobs", intObs ? "int" : "send");
    put("load", load);
    put("payload_div", payloadDiv);
    put("params", clean(paramText));
    put("sim_time", simTime);
    put("warmup", warmup);

    double meas = simTime - warmup;
    std::vector<float> all;
    double dSum = 0;
    long lostA = 0, lostB = 0;
    std::vector<double> U(T), L(T), M(T);
    double jn = 0, jd = 0;
    for (int k = 0; k < T; ++k)
    {
        for (float x : m2_delay[k])
        {
            dSum += x;
        }
        all.insert(all.end(), m2_delay[k].begin(), m2_delay[k].end());
        lostA += m2_lostAcc[k];
        lostB += m2_lostBb[k];
        double lost = m2_lostAcc[k] + m2_lostBb[k], n = lost + m2_delay[k].size();
        U[k] = n > 0 ? (lost + m2_late[k]) / n : 0;
        L[k] = n > 0 ? lost / n : 0;
        M[k] = double(m2_slow[k]) / std::max<long>(m2_cnt[k], 1);
        jn += m_sc.tiers[k].weight * U[k];
        jd += m_sc.tiers[k].weight;
    }
    double nDel = double(all.size()), n = nDel + lostA + lostB;
    double D = nDel > 0 ? dSum / nDel : 0, Dacc = nDel > 0 ? m2_dAcc / nDel : 0;
    double La = lostA / n, Lb = lostB / n;
    double Pw = m2_genBytes / meas + P("p_idle_Bps", 2500.0);
    double al = P("alpha", 1.0), be = P("beta", 20.0), ga = P("gamma", 2e-9);
    // J: mean delay of delivered packets, share of packets lost, telemetry bytes
    put("J", al * D + be * (La + Lb) + ga * Pw);
    put("J_acc", al * Dacc + be * La);
    put("J_bb", al * (D - Dacc) + be * Lb);
    put("D", D);
    put("D99", Quantile(all, 0.99));
    put("L", La + Lb);
    put("L_acc", La);
    put("L_bb", Lb);
    put("JMC", jn / jd);
    double E = std::max<long>(m_epochs, 1);
    put("J_v1", m_Jsum / E); // the cost of model 1, for comparison
    double N10 = std::max<long>(m2_n, 1);
    // an oracle knows the state: its monitoring columns would describe a twin it does not use
    double none = std::nan("");
    put("F", oracle ? none : m2_F / N10);
    put("F_100ms", oracle ? none : m_Fsum / E);
    put("skill", oracle ? none : m2_skill / N10);
    put("age", oracle ? none : m2_age / N10);
    long drops = m_telDrop, gen = m_telGen;
    double tdm = m_telArrAll ? m_telDelayAll / m_telArrAll : 0;
    double rate = gen / (meas * m_N);
    put("tel_gen", gen);
    put("tel_drop", drops);
    put("tel_drop_acc", m_telDropAcc);
    put("tel_Bps", m2_genBytes / meas);
    put("tel_rate", rate);
    put("tel_delay", tdm);
    put("kappa", (trigger.empty() && taus.empty() ? tau : rate) * tdm);
    for (int k = 0; k < T; ++k)
    {
        const std::string& s = m_sc.tiers[k].name;
        double c = std::max<long>(m2_cnt[k], 1);
        put("F_" + s, m2_Fk[k] / N10);
        put("skill_" + s, m2_skillK[k] / N10);
        put("age_" + s, m2_ageK[k] / c);
        put("agevio_" + s, m2_ageVio[k] / c);
        put("fvio_" + s, m2_fVio[k] / c);
        long cum = 0;
        size_t b = 0;
        for (; b < m2_ageHist[k].size() && cum < std::ceil(0.99 * c); ++b)
        {
            cum += m2_ageHist[k][b];
        }
        put("age99_" + s, b * 0.01);
        long lg = 0;
        for (int i = 0; i < m_N; ++i)
        {
            lg = m_sc.devices[i].tier == k ? std::max(lg, m2_longest[i]) : lg;
        }
        put("longest_" + s, lg * 0.01);
        put("U_" + s, U[k]);
        put("loss_" + s, L[k]);
        put("slow_" + s, M[k]);
        put("D99_" + s, Quantile(m2_delay[k], 0.99));
        put("d_" + s, m2_arr[k] ? m2_dSum[k] / m2_arr[k] : 0);
        double ub = 0;
        int nb = 0;
        for (int i = 0; i < m_N; ++i)
        {
            if (m_sc.devices[i].tier == k)
            {
                ub += m_accessTxBytes[i] * 8.0 / (m_sc.devices[i].accessCapS1 * scale * meas);
                nb++;
            }
        }
        put("util_" + s, nb ? ub / nb : 0);
    }
    long nr = 0;
    for (auto& q : m_cq)
    {
        nr += q->nReplaced;
    }
    put("replaced", nr);
    bool fresh = !std::ifstream(outFile2).good();
    std::ofstream out(outFile2, std::ios::app);
    if (fresh)
    {
        out << h.str() << "\n";
    }
    out << o.str() << "\n";
}

void
FbtsSim::WriteRow()
{
    int T = int(m_sc.tiers.size());
    bool fresh = !std::ifstream(outFile).good();
    std::ofstream out(outFile, std::ios::app);
    out.precision(10);
    const char* cn[] = {"IN", "LOAD", "FREE"};
    bool extra = infofree || anchorT > 0 || queue != "droptail";
    if (fresh)
    {
        out << "scenario,scale,tau,condition,seed,prod_pkt,epochs,J,Dbar,L,F,Dpkt,age";
        for (auto& tr : m_sc.tiers)
        {
            out << ",F_" << tr.name << ",agevio_" << tr.name << ",late_" << tr.name << ",loss_"
                << tr.name << ",U_" << tr.name << ",util_access_" << tr.name;
        }
        out << ",JMC,tel_gen,tel_drop,tel_drop_access,tel_delay_mean,kappa";
        out << (extra ? ",policy,queue,replace,tel_replaced\n" : "\n");
    }
    double E = std::max<long>(m_epochs, 1);
    double meas = simTime - warmup;
    out << m_sc.name << "," << scale << "," << tau << "," << cn[cond] << (frozen ? "_FZ" : "")
        << "," << seed << ","
        << prodPkt << "," << m_epochs << "," << m_Jsum / E << "," << m_Dsum / E << ","
        << m_Lsum / E << "," << m_Fsum / E << "," << (m_Dn ? m_DpktSum / m_Dn : 0) << ","
        << m_ageSum / E;
    double jmcNum = 0, jmcDen = 0;
    for (int k = 0; k < T; ++k)
    {
        double age = m_ageN[k] ? double(m_ageViol[k]) / m_ageN[k] : 0;
        double late = m_lateN[k] ? double(m_late[k]) / m_lateN[k] : 0;
        double loss = m_tierSent[k] > 0 ? m_tierDrop[k] / m_tierSent[k] : 0;
        double U = 1 - (1 - loss) * (1 - late);
        jmcNum += m_sc.tiers[k].weight * U;
        jmcDen += m_sc.tiers[k].weight;
        double ub = 0;
        int nb = 0;
        for (int i = 0; i < m_N; ++i)
        {
            if (m_sc.devices[i].tier == k)
            {
                double cap = m_sc.devices[i].accessCapS1 * scale;
                ub += m_accessTxBytes[i] * 8.0 / (cap * meas);
                nb++;
            }
        }
        out << "," << m_FsumTier[k] / E << "," << age << "," << late << "," << loss << "," << U
            << "," << (nb ? ub / nb : 0);
    }
    double tdm = m_telArrAll ? m_telDelayAll / m_telArrAll : 0;
    out << "," << (jmcDen > 0 ? jmcNum / jmcDen : 0) << "," << m_telGen << "," << m_telDrop
        << "," << m_telDropAcc << "," << tdm << "," << tau * tdm;
    if (extra)
    {
        long nr = 0;
        for (auto& q : m_cq)
        {
            nr += q->nReplaced;
        }
        out << "," << (infofree ? "infofree" : anchorT > 0 ? "anchored" : "published") << ","
            << queue << "," << replace << "," << nr;
    }
    out << "\n";
}

void
FbtsSim::Run()
{
    Build();
    Install();
    Simulator::Stop(Seconds(simTime + 1e-6));
    Simulator::Run();
    if (selftest)
    {
        std::cout << "hop delays checked " << m_stN << ", outside the FIFO bounds " << m_stBad << "\n";
    }
    if (outFile2.empty())
    {
        WriteRow();
    }
    else
    {
        WriteRow2();
    }
    Simulator::Destroy();
}

int
main(int argc, char* argv[])
{
    FbtsSim sim;
    std::string condition = "IN";
    CommandLine cmd(__FILE__);
    cmd.AddValue("scenario", "scenario file (absolute path)", sim.scenarioFile);
    cmd.AddValue("scale", "capacity scale s", sim.scale);
    cmd.AddValue("tau", "sampling rate (samples/s)", sim.tau);
    cmd.AddValue("condition", "IN, LOAD, FREE, IN_FZ or FREE_FZ", condition);
    cmd.AddValue("splitIn", "frozen conditions: file with one split per device", sim.splitIn);
    cmd.AddValue("splitOut", "write the split at the end of warm-up to this file", sim.splitOut);
    cmd.AddValue("seed", "seed", sim.seed);
    cmd.AddValue("prodPkt", "production packet size on the wire (bytes)", sim.prodPkt);
    cmd.AddValue("simTime", "simulated time (s)", sim.simTime);
    cmd.AddValue("warmup", "warm-up (s)", sim.warmup);
    cmd.AddValue("out", "CSV file to append to", sim.outFile);
    cmd.AddValue("infofree", "send no telemetry and act on the prior", sim.infofree);
    cmd.AddValue("anchorT", "confidence time constant of the anchored controller (s), 0 = off", sim.anchorT);
    cmd.AddValue("queue", "droptail, fifo, prio or prio_shared", sim.queue);
    cmd.AddValue("replace", "a new sample replaces a waiting one of the same device", sim.replace);
    std::string phase, linkobs, trig;
    cmd.AddValue("model", "1 (records up to release 2.4.0) or 2", sim.model);
    cmd.AddValue("phase", "sync or random; default by model", phase);
    cmd.AddValue("linkobs", "send or int; default by model", linkobs);
    cmd.AddValue("out2", "model 2: CSV file to append to", sim.outFile2);
    cmd.AddValue("taus", "one sampling rate per tier, comma separated", sim.tausText);
    cmd.AddValue("estimator", "prior, hold or mean", sim.estimator);
    cmd.AddValue("oracle", "route on the true link delays, without telemetry", sim.oracle);
    cmd.AddValue("trigger", "err:<threshold> or aoi:<seconds>", trig);
    cmd.AddValue("load", "multiplier of the production rate at fixed capacity", sim.load);
    cmd.AddValue("payloadDiv", "divide the sample sizes by this, with the same buffers", sim.payloadDiv);
    cmd.AddValue("cbsShare", "tests only: reserved share of every link", sim.cbsShare);
    cmd.AddValue("selftest", "check the measured hop delays against the queues", sim.selftest);
    cmd.AddValue("param", "override scenario parameters: key=value,key=value", sim.paramText);
    cmd.Parse(argc, argv);
    NS_ABORT_MSG_IF(sim.model != 1 && sim.model != 2, "--model must be 1 or 2");
    NS_ABORT_MSG_IF((sim.model == 2) != !sim.outFile2.empty(), "--model=2 and --out2 go together");
    phase = phase.empty() ? (sim.model == 2 ? "random" : "sync") : phase;
    linkobs = linkobs.empty() ? (sim.model == 2 ? "int" : "send") : linkobs;
    NS_ABORT_MSG_IF(phase != "sync" && phase != "random", "unknown --phase");
    NS_ABORT_MSG_IF(linkobs != "send" && linkobs != "int", "unknown --linkobs");
    NS_ABORT_MSG_IF(linkobs == "int" && sim.model == 1, "--linkobs=int needs --model=2");
    sim.rndPhase = phase == "random";
    sim.intObs = linkobs == "int";
    sim.symLoad = sim.model == 2;
    NS_ABORT_MSG_IF(sim.estimator != "prior" && sim.estimator != "hold" && sim.estimator != "mean",
                    "unknown --estimator");
    if (!sim.tausText.empty())
    {
        std::istringstream ts(sim.tausText);
        std::string x;
        while (std::getline(ts, x, ','))
        {
            sim.taus.push_back(std::stod(x));
        }
    }
    if (!trig.empty())
    {
        auto c = trig.find(':');
        sim.trigger = trig.substr(0, c);
        NS_ABORT_MSG_IF(c == std::string::npos || (sim.trigger != "err" && sim.trigger != "aoi"),
                        "unknown --trigger");
        sim.trigThr = std::stod(trig.substr(c + 1));
        sim.tau = 0;
    }
    const std::vector<std::string> queues{"droptail", "fifo", "prio", "prio_shared",
                                          "tel", "tel_shared", "cbs", "cbs_shared"};
    NS_ABORT_MSG_IF(std::find(queues.begin(), queues.end(), sim.queue) == queues.end(),
                    "unknown --queue");
    NS_ABORT_MSG_IF(sim.replace && sim.queue == "droptail", "--replace needs --queue");
    if (sim.infofree || sim.oracle)
    {
        sim.tau = 0;
        sim.taus.clear();
    }
    if (condition == "IN_FZ" || condition == "FREE_FZ")
    {
        sim.frozen = true;
        condition = condition.substr(0, condition.size() - 3);
        NS_ABORT_MSG_IF(sim.splitIn.empty(), "frozen conditions need --splitIn");
    }
    if (condition == "IN")
    {
        sim.cond = IN_BAND;
    }
    else if (condition == "LOAD")
    {
        sim.cond = LOAD_ONLY;
    }
    else if (condition == "FREE")
    {
        sim.cond = FREE_OOB;
    }
    else
    {
        NS_ABORT_MSG_IF(condition != "LATE" && condition != "PROBE",
                        "condition must be IN, LOAD, FREE, LATE, PROBE, IN_FZ or FREE_FZ");
        NS_ABORT_MSG_IF(sim.model != 2, "LATE and PROBE need --model=2");
        NS_ABORT_MSG_IF(condition == "LATE" && sim.queue != "droptail" && sim.queue != "fifo",
                        "LATE is defined for FIFO queues");
        sim.cond = condition == "LATE" ? LATE_ONLY : PROBE_ONLY;
    }
    NS_ABORT_MSG_IF(sim.scenarioFile.empty(), "--scenario is required");
    sim.Run();
    return 0;
}
