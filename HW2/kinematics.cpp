#include "simulation/kinematics.h"

#include <iostream>
#include "Eigen/Dense"
#include "acclaim/bone.h"
#include "util/helper.h"

namespace kinematics {

void forwardSolver(const acclaim::Posture& posture, acclaim::Bone* bone) {
    // TODO#1: Forward Kinematic
    // Hint:
    // - Traverse the skeleton tree from root to leaves.
    // - Compute each bone's global rotation and global position.
    // - Use local rotation (from posture) and bone hierarchy (parent rotation, offset, etc).
    // - Remember to update both bone->start_position and bone->end_position.
    // - Use bone->rotation to store global rotation (after combining parent, local, etc).

    if (!bone) return;
    int idx = bone->idx;

    Eigen::Vector4d localeuler = posture.bone_rotations[idx];
    Eigen::Quaterniond localquat = util::rotateDegreeZYX(localeuler);

    // root bone
    if (bone->parent == nullptr) {
        bone->start_position = posture.bone_translations[idx];
        bone->rotation = Eigen::Affine3d(localquat);
    } 
    // other bones
    else {
        bone->start_position = bone->parent->end_position + posture.bone_translations[idx];
        bone->rotation = bone->parent->rotation * bone->rot_parent_current * Eigen::Affine3d(localquat);
    }

    // end point position
    Eigen::Vector3d dir3 = bone->dir.head<3>().normalized() * bone->length;
    Eigen::Vector3d worlddir = bone->rotation.rotation() * dir3;
    bone->end_position = bone->start_position + Eigen::Vector4d(worlddir.x(), worlddir.y(), worlddir.z(), 0.0);

    //dfs to update the bone's end position
    if (bone->child) forwardSolver(posture, bone->child);
    if (bone->sibling) forwardSolver(posture, bone->sibling);

}

Eigen::VectorXd pseudoInverseLinearSolver(const Eigen::Matrix4Xd& Jacobian, const Eigen::Vector4d& target) {
    Eigen::VectorXd deltatheta;
    // TODO#2: Inverse linear solver (find x which min(| jacobian * x - target |))
    // Hint:
    //   1. Linear algebra - least squares solution
    //   2. https://en.wikipedia.org/wiki/Moore%E2%80%93Penrose_inverse#Construction
    // Note:
    //   1. SVD or other pseudo-inverse method is useful
    //   2. Some of them have some limitation, if you use that method you should check it.

    Eigen::Vector3d t = target.head<3>();

    // SVD decomposition the Jacobian matrix
    Eigen::JacobiSVD<Eigen::MatrixXd> svd(Jacobian.topRows(3), Eigen::ComputeThinU | Eigen::ComputeThinV);

    // compute the pseudo-inverse
    Eigen::VectorXd singular_values = svd.singularValues();
    Eigen::MatrixXd S_inv = Eigen::MatrixXd::Zero(svd.matrixV().cols(), svd.matrixU().cols());

    const double epsilon = 1e-5;
    for (int i = 0; i < singular_values.size(); ++i) {
        if (singular_values(i) > epsilon) {
            S_inv(i, i) = 1.0 / singular_values(i);
        }
    }

    Eigen::MatrixXd J_pinv = svd.matrixV() * S_inv * svd.matrixU().transpose();

    deltatheta = J_pinv * t;
    return deltatheta;

}

/**
 * @brief Perform inverse kinematics (IK)
 *
 * @param target_pos The position where `end_bone` will move to.
 * @param obs_pos The position where the obstacle is at
 * @param obsActive Whether the obstacle is active or not
 * @param start_bone This bone is the last bone you can move while doing IK
 * @param end_bone This bone will try to reach `target_pos`
 * @param posture The original AMC motion's reference, you need to modify this
 *
 * @return True if IK is stable (HW2 bonus)
 */
bool inverseJacobianIKSolver(const Eigen::Vector4d& target_pos, const Eigen::Vector4d& obs_pos, bool obsActive,
                             acclaim::Bone* start_bone, acclaim::Bone* end_bone, acclaim::Posture& posture) {
    constexpr int max_iteration = 1000;
    constexpr double epsilon = 1E-3;
    constexpr double step = 0.1;
    constexpr double obsAvoidThreshold = 1.01;  // if bone is within 1 unit from obstacle
    
    // Since bone stores in bones[i] that i == bone->idx, we can use bone - bone->idx to find bones[0] which is the
    // root.
    acclaim::Bone* root_bone = start_bone - start_bone->idx;
    
    // TODO#3:
    // Perform inverse kinematics (IK)
    // HINTs will tell you what should do in that area.
    // Of course you can ignore it (Any code below this line) and write your own code.
    acclaim::Posture original_posture(posture);

    size_t bone_num = 0;
    std::vector<acclaim::Bone*> boneList;
    acclaim::Bone* current = end_bone;

    // TODO#3-1: 
    // Calculate number of bones need to move to perform IK, store in `bone_num`
    // (a.k.a. how may bones from end_bone to its parent than to start_bone (include both side))
    // Store the bones need to move to perform IK into boneList
    // Hint:
    //   1. Traverse from end_bone to start_bone is easier than start to end (since there is only 1 parent)
    //   2. If start bone is not reachable from end. Go to root first.
    // Note:
    //   1. Both start and end should be in the list
    
    bool visited = false;
    while (current != root_bone) {
        boneList.push_back(current);
        if (current == start_bone) {
            visited = true;
            break;
        }
        current = current->parent;
    }
    if (!visited) {
        while (current != root_bone) {
            boneList.push_back(current);
            current = current->parent;
        }
    }
    bone_num = boneList.size();

    bool stable;
    Eigen::Matrix4Xd Jacobian(4, 3 * bone_num);
    Jacobian.setZero();
    for (int iter = 0; iter < max_iteration; ++iter) {
        stable = true;
        forwardSolver(posture, root_bone);
        Eigen::Vector4d desiredVector = target_pos - end_bone->end_position;

        if (desiredVector.norm() < epsilon) {
            break;
        }
        // TODO#3-2 (compute jacobian)
        //   1. Compute arm vectors
        //   2. Compute jacobian columns, store in `Jacobian`
        // Hint:
        //   1. You should not put rotation in jacobian if it doesn't have that DoF.
        //   2. jacobian.col(/* some column index */) = /* jacobian column */

        for (size_t i = 0; i < bone_num; i++) {
           acclaim::Bone* bone = boneList[i];

           Eigen::Vector4d arm_vector = end_bone->end_position - bone->start_position;
           Eigen::Affine3d rotation = bone->rotation;
           if (bone->dofrx) {
               Eigen::Vector4d jacobian_col = bone->rotation.matrix().col(0).cross3(arm_vector);
               Jacobian.col(3 * i + 0) = jacobian_col;
           }
           if (bone->dofry) {
               Eigen::Vector4d jacobian_col = bone->rotation.matrix().col(1).cross3(arm_vector);
               Jacobian.col(3 * i + 1) = jacobian_col;
           }
           if (bone->dofrz) {
               Eigen::Vector4d jacobian_col = bone->rotation.matrix().col(2).cross3(arm_vector);
               Jacobian.col(3 * i + 2) = jacobian_col;
           }
        }

        // TODO#3-3 (obstacle avoidance)
        //  1. Iterate through all bones in `boneList`.
        //  2. Compute the center of each bone (average of start and end positions).
        //  3. Calculate the vector from obstacle center to bone center.
        //  4. If distance is below threshold, compute repulsive vector.
        //  5. Add this repulsive vector to `desiredVector`.
        // Hint:
        // - Use a constant threshold distance to determine proximity.
        // - The repulsive vector should point away from the obstacle.
        // - Use `.head<3>().norm()` to compute 3D distance from a 4D vector.
        // - Normalize the repulsive vector and scale it based on how close it is.
        
        
        if (obsActive) {
            for (long long i = 0; i < bone_num; i++) {
                current = boneList[i];
                Eigen::Vector4d boneCenter = (current->start_position + current->end_position) / 2.0;
                Eigen::Vector4d obsDiff = boneCenter - obs_pos;
                double dist = obsDiff.head<3>().norm();
                if (dist < obsAvoidThreshold) {
                    Eigen::Vector4d repulse = obsDiff.normalized() * (obsAvoidThreshold - dist);
                    desiredVector += repulse;
                }
            }
        }

        Eigen::VectorXd deltatheta = step * pseudoInverseLinearSolver(Jacobian, desiredVector);
                 
        // TODO#3-4 (update rotation)
        //   Update `posture.bone_rotation` (in euler angle / degrees) using deltaTheta
        // Hint:
        //   1. You can ignore rotation limit of the bone.
        // Bonus:
        //   1. You cannot ignore rotation limit of the bone.

        for (size_t i = 0; i < bone_num; ++i) {
            // get the bone pointer and its index
            acclaim::Bone* b = boneList[i];
            int idx = b->idx;
        
            // extract the 3-element delta θ for this bone
            Eigen::Vector3d dTheta = deltatheta.segment<3>(3 * i);
        
            // convert to degrees and build a 4D vector so we can add directly
            Eigen::Vector4d dDeg = util::toDegree(Eigen::Vector4d(dTheta.x(), dTheta.y(), dTheta.z(), 0.0));
        
            // update the stored Euler angles
            Eigen::Vector4d& rot = posture.bone_rotations[idx];
            rot += dDeg;
        
            // clamp each axis to [min, max], mark stable=false if we hit a limit
            if (rot[0] < b->rxmin) { rot[0] = b->rxmin; stable = false; }
            else if (rot[0] > b->rxmax) { rot[0] = b->rxmax; stable = false; }
        
            if (rot[1] < b->rymin) { rot[1] = b->rymin; stable = false; }
            else if (rot[1] > b->rymax) { rot[1] = b->rymax; stable = false; }
        
            if (rot[2] < b->rzmin) { rot[2] = b->rzmin; stable = false; }
            else if (rot[2] > b->rzmax) { rot[2] = b->rzmax; stable = false; }
        }

    }
    // TODO#3-5
    // Return whether IK is stable
    // i.e. whether the ball is reachable
    // Hint:
    //      1. comment out the line here and return whether the IK is stable or not
    //      2. if the ball is reachable,  swinging its hand in air
    

    if (!stable) {
        posture = original_posture;
        forwardSolver(posture, root_bone);
    }
    return stable;

}

}  // namespace kinematics
